using ForwardDiff

@testset "Shared linear and nonlinear AssemblyCache" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2,order=1)
        P=Field([Material("body")];type=:ScalarField,dim=2,fieldName=:p)
        U=Field([Material("body")];type=:VectorField,dim=2,fieldName=:u)
        B=Grad(P)
        c1=AssemblyCache()
        @test NonlinearAssemblyCache === AssemblyCache
        @test isempty(c1.patterns)

        form=B⋅B
        K0=∫(form;Ω="body",threads=1)
        K1=∫(form;Ω="body",cache=c1,threads=1)
        @test K1.A ≈ K0.A
        @test length(c1.patterns)==1
        @test all(iszero,c1.patterns[1][4].nzval)
        # New coefficient values and quadrature rules use the same structure.
        k=ScalarField(P,"body",(x,y,z)->1+x)
        K2=∫(B⋅k⋅B;Ω="body",cache=c1,gauss=:reduced,threads=1)
        @test K2.A ≈ ∫(B⋅k⋅B;Ω="body",gauss=:reduced,threads=1).A
        @test length(c1.patterns)==1
        @test K1.A ≈ K0.A
        K1.A.nzval .= 0
        dropzeros!(K1.A)
        @test ∫(B,B;Ω="body",cache=c1,threads=1).A ≈ K0.A
        @test ∫Ω("body",form;cache=c1,threads=1).A ≈ K0.A
        @test ∫(form;Ω="body",cache=nothing,threads=1).A ≈ K0.A

        # Weak sums and scalar weights use the same pattern.
        sumform=form+B⋅2.0⋅B
        @test ∫(sumform;Ω="body",cache=c1,threads=1).A ≈ ∫(sumform;Ω="body",threads=1).A
        @test ∫(2.0*form;Ω="body",cache=c1,threads=1).A ≈ 2K0.A
        @test length(c1.patterns)==1
        # A load-vector integration accepts cache but creates no entry.
        @test ∫(P⋅1.0;Ω="body",cache=c1,threads=1).a ≈ ∫(P⋅1.0;Ω="body",threads=1).a
        @test ∫(2.0*(P⋅1.0);Ω="body",cache=c1,threads=1).a ≈ ∫(2.0*(P⋅1.0);Ω="body",threads=1).a
        @test length(c1.patterns)==1

        # Boundary and compound forms.
        Kb=∫Γ("right",P⋅P;cache=c1,threads=1)
        @test Kb.A ≈ ∫(P⋅P;Γ="right",threads=1).A
        @test length(c1.patterns)==2
        Bc=B+[1.0;0.4;;]⋅P
        formc=Bc'⋅Bc
        @test ∫(formc;Ω="body",cache=c1,threads=1).A ≈ ∫(formc;Ω="body",threads=1).A
        @test length(c1.patterns)==2
        # Mixed compound forms, including off-diagonal blocks.
        A=Div(U)+Id(P)
        formm=A'⋅A
        @test ∫(formm;Ω="body",cache=c1,threads=1).A ≈ ∫(formm;Ω="body",threads=1).A
        @test length(c1.patterns)==5
        @test ∫(formm;Ω="body",cache=c1,threads=:auto).A ≈ ∫(formm;Ω="body",threads=1).A
        @test length(c1.patterns)==5

        raw=build_csc_pattern(P,P;Ω="body")
        @test_throws ArgumentError ∫(form;Ω="body",cache=c1,csc_matrix=raw,threads=1)
        @test_throws ArgumentError ∫(form;Ω="body",cache=c1,assembly=:ijv,threads=1)
        @test_throws ArgumentError ∫(formc;Ω="body",cache=c1,csc_matrix=raw,threads=1)
        @test_throws ArgumentError ∫(sumform;Ω="body",cache=c1,assembly=:ijv,threads=1)
        @test_throws ArgumentError ∫(form;Ω="body",cache=c1,gauss=:gll,threads=1)
        # Raw caller-supplied CSC remains the original accumulating API.
        Kr=∫(form;Ω="body",csc_matrix=raw,threads=1)
        @test Kr.A === raw
        Kr2=∫(form;Ω="body",csc_matrix=raw,threads=1)
        @test Kr2.A ≈ 2K0.A

        empty!(c1)
        @test isempty(c1.patterns)
        @test ∫(form;Ω="body",cache=c1,threads=1).A ≈ K0.A
        @test length(c1.patterns)==1

        # Share the same cache with nonlinear and mixed linear/nonlinear forms.
        if Base.get_extension(LowLevelFEM,:LowLevelFEMForwardDiffExt)!==nothing
            p=scalarField(P,"body",(x,y,z)->x+y)
            law=Nonlinear(identity)
            r,K=∫(B'⋅law(B(p));Ω="body",cache=c1,threads=1)
            @test K.A ≈ K0.A
            @test r.a ≈ (K0*p).a
            @test length(c1.patterns)==1
            r2,K2=∫(B'⋅law(B(p))+P⋅P;Ω="body",cache=c1,threads=1)
            M=∫(P⋅P;Ω="body",threads=1)
            @test K2.A ≈ K0.A+M.A
            @test r2.a ≈ ((K0+M)*p).a
            @test length(c1.patterns)==1
        end
    end
end

@testset "Nonlinear reference geometry cache" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=2)
        mat = Material("body")
        U = Field([mat]; type=:VectorField, dim=2, fieldName=:u)
        Q = Field([mat]; type=:ScalarField, dim=2, fieldName=:p, reducedOrder=true)
        u = vectorField(U, "body", [(x,y,z)->0.1*x, (x,y,z)->0.2*y, 0.0])
        p = scalarField(Q, "body", (x,y,z)->1+x)
        response = Nonlinear((d,p)->d*(1+p^2))
        D = Div(U)
        first_term(p) = D' ⋅ response(D(u), Q(p))
        form(p) = first_term(p) + Q ⋅ response(D(u), Q(p))
        cache = NonlinearAssemblyCache()

        ∫(first_term(p); Ω="body", cache, threads=1)
        @test length(cache.geometry) == 1
        volume = only(values(cache.geometry))
        r, K = ∫(form(p); Ω="body", cache, threads=1)
        r0, K0 = ∫(form(p); Ω="body", threads=1)
        @test only(values(cache.geometry)) === volume
        @test r.a == r0.a
        @test K.A == K0.A

        # Opting out of geometry reuse keeps the CSC pattern cache active.
        patterns_only = AssemblyCache(; geometry=false)
        rp, Kp = ∫(form(p); Ω="body", cache=patterns_only, threads=1)
        @test patterns_only.geometry === nothing
        @test !isempty(patterns_only.patterns)
        @test rp.a == r0.a
        @test Kp.A == K0.A

        # Current fields, coefficients and quadrature may change independently.
        p2 = 2.0*p
        for gauss in (:reduced, "Gauss3")
            r, K = ∫(form(p2); Ω="body", weight=p, gauss, cache, threads=:auto)
            r0, K0 = ∫(form(p2); Ω="body", weight=p, gauss, threads=1)
            @test r.a ≈ r0.a
            @test K.A ≈ K0.A
        end
        @test length(cache.geometry) == 3

        # Boundary geometry has tangential gradients and its own metric.
        face = first_term(p)
        r, K = ∫(face; Γ="right", cache, threads=1)
        r0, K0 = ∫(face; Γ="right", threads=1)
        @test r.a == r0.a
        @test K.A == K0.A
        @test length(cache.geometry) == 4
        L = Grad(Q) ⋅ Grad(Q)
        @test ∫(L; cache, threads=1).A ≈ ∫(L; threads=1).A
        @test length(cache.geometry) == 4

        # A coordinate edit with the same connectivity refreshes geometry.
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        i = argmax(view(xyz, 1:3:length(xyz)))
        xyz_new = xyz[3i-2:3i]
        xyz_new[1] += 0.05
        gmsh.model.mesh.setNode(tags[i], xyz_new, Float64[])
        r, K = ∫(form(p); Ω="body", cache, threads=1)
        r0, K0 = ∫(form(p); Ω="body", threads=1)
        @test r.a == r0.a
        @test K.A == K0.A
        @test all(batch -> batch !== volume, values(cache.geometry))

        @test empty!(cache) === cache
        @test isempty(cache.geometry)
        @test isempty(cache.patterns)
        r, K = ∫(form(p); Ω="body", cache, threads=1)
        @test r.a == r0.a
        @test K.A == K0.A
    end
end

@testset "AssemblyCache refreshes a changed physical group" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2)
        P = Field([Material("body")];type=:ScalarField,dim=2,fieldName=:p)
        p = scalarField(P,"body",(x,y,z)->1+x)
        right = only(gmsh.model.getEntitiesForPhysicalName("right"))[2]
        left = only(gmsh.model.getEntitiesForPhysicalName("left"))[2]
        group = gmsh.model.addPhysicalGroup(1,[right],-1,"moving_edge")

        B = Id(P)+Id(P)
        forms = (P⋅P, 2*(P⋅P), B'⋅B, Potential(s -> s^2/2)(P(p)))
        caches = map(_ -> AssemblyCache(), forms)
        before = map(forms,caches) do form, cache
            ∫(form;Γ="moving_edge",cache,threads=1)
            only(cache.patterns)[4]
        end

        gmsh.model.removePhysicalGroups([(1,group)])
        gmsh.model.addPhysicalGroup(1,[left],group,"moving_edge")

        for (form,cache,old_pattern) in zip(forms,caches,before)
            result = ∫(form;Γ="moving_edge",cache,threads=:auto)
            expected = ∫(form;Γ="moving_edge",threads=1)
            if result isa Tuple
                @test first(result).a ≈ first(expected).a
                @test last(result).A ≈ last(expected).A
            else
                @test result.A ≈ expected.A
            end
            pattern = only(cache.patterns)[4]
            @test pattern !== old_pattern
            ∫(form;Γ="moving_edge",cache,threads=1)
            @test only(cache.patterns)[4] === pattern
        end
    end
end
