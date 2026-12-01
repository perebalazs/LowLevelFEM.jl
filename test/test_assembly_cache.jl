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
