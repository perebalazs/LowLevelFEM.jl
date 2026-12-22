using ForwardDiff

@testset "Nonlinear assembly modes" begin
    @test Nonlinear(identity).mode === :auto
    @test_throws ArgumentError Nonlinear(identity; mode=:unknown)
    @test_throws ArgumentError Nonlinear(identity; mode="interactive")
    @test Nonlinear(Nonlinear{Function}(abs2))(3.0) == 9.0
    @test Nonlinear(Base.Fix2(^, 2); mode=:interactive)(3.0) == 9.0

    with_test_gmsh() do
        line_mesh(n=2, order=2)
        U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u)
        G = Grad(U)
        u = scalarField(U, "body", (x,y,z) -> x/2)
        initial = scalarField(U, "body", 0.0)
        support = [BoundaryCondition("left"; field=U, u=0.0)]
        f = ∫(U ⋅ 0.625; Γ="right")
        reaction = ∫(U ⋅ (-0.625); Γ="left")
        tangent = ∫(G ⋅ 1.75 ⋅ G)

        # ForwardDiff's input type identifies which assembly code ran.
        seen = Ref{Any}()
        law(g) = (seen[] = typeof(g); g + g^3)
        direct, stepped = Dict{Symbol,Type}(), Dict{Symbol,Type}()
        for mode in (:auto, :interactive, :production)
            σ = Nonlinear(law; mode)
            @test σ(0.5) == 0.625
            assemble = (λ,s) -> begin
                r, K = ∫(G' ⋅ σ(G(s)); threads=1)
                return r - λ*f, K
            end
            r, K = assemble(0.0, u)
            direct[mode] = seen[]
            @test r.a ≈ f.a + reaction.a
            @test K.A ≈ tangent.A
            v = solveField(assemble; support, initial, nonlinear=true, steps=2)
            stepped[mode] = seen[]
            @test v.a ≈ u.a
            assemble(1.0, v)
            @test seen[] === direct[mode]
            if mode === :auto
                stateful = (λ,s,h) -> (assemble(λ,s)..., h+1)
                w, h = solveField(stateful; support, initial, nonlinear=true, steps=2, state=0)
                @test w.a ≈ u.a
                @test h == 2
                @test seen[] === stepped[mode]
                @test solveField(assemble; support, initial, nonlinear=true).a ≈ u.a
                @test seen[] === direct[mode]
                broken = (λ,s) -> error("assembly failed")
                @test_throws ErrorException solveField(broken; support, initial, nonlinear=true, steps=2)
                assemble(1.0, v)
                @test seen[] === direct[mode]
            end
        end
        @test direct[:auto] === direct[:interactive] === stepped[:interactive]
        @test stepped[:auto] === stepped[:production] === direct[:production]
        @test direct[:interactive] !== direct[:production]
    end
end

@testset "Energy Gradient and Derivative" begin
    F = [1.1 0.2 -0.1; 0.03 0.9 0.07; 0.06 -0.04 1.2]
    weights = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]
    ψ(F,p) = sum(weights .* F.^2)/2 + p*sum(F) - p^2/8
    p = 0.4
    expected = weights .* F .+ p
    @test Gradient(H -> ψ(H,p),F) ≈ expected
    @test size(Gradient(H -> ψ(H,p),F)) == size(F)
    @test Gradient(H -> ψ(H,p),F) == ForwardDiff.gradient(H -> ψ(H,p),F)
    @test Derivative(q -> ψ(F,q),p) ≈ sum(F)-p/4
    @test Gradient(x -> sum(abs2,x),[1.,2.,3.]) == [2.,4.,6.]
    @test Derivative(x -> x^3,2.) == 12.
    S = LowLevelFEM.SMatrix{3,3}(F)
    @test Gradient(H -> ψ(H,p),S) ≈ expected

    tangent = ForwardDiff.jacobian(vec(F)) do x
        vec(Gradient(H -> ψ(H,p),reshape(x,3,3)))
    end
    @test tangent ≈ Diagonal(vec(weights))
    @test ForwardDiff.derivative(q -> sum(Gradient(H -> ψ(H,q),F)),p) ≈ 9.
    @test ForwardDiff.gradient(H -> Derivative(q -> ψ(H,q),p),F) ≈ ones(3,3)

    with_test_gmsh() do
        structured_rect_mesh(n=1,order=2)
        T = Field([Material("body")];type=:ScalarField,dim=2,fieldName=:t)
        t = scalarField(T,"body",(x,y,z)->0.2+x+y)
        B = Grad(T)
        density(s,g) = (1+s^2)*dot(g,g)/2 + s^4/4
        flux = Nonlinear((s,g) -> Gradient(h -> density(s,h),g))
        source = Nonlinear((s,g) -> Derivative(q -> density(q,g),s))
        r,K = ∫(B'⋅flux(T(t),B(t)) + T⋅source(T(t),B(t));threads=1)
        direct_flux = Nonlinear((s,g)->(1+s^2)*g)
        direct_source = Nonlinear((s,g)->s*dot(g,g)+s^3)
        rr,KK = ∫(B'⋅direct_flux(T(t),B(t))+T⋅direct_source(T(t),B(t));threads=1)
        @test r.a ≈ rr.a
        @test K.A ≈ KK.A
        @test K.A ≈ K.A'

        # Both the value and gradient arguments contribute to the same field.
        w = ScalarField(T,"body",(x,y,z)->1+x)
        ψ = Potential((s,g,c) -> c*density(s,g))
        rp,Kp = ∫(ψ(T(t),B(t),w);cache=AssemblyCache(),threads=:auto)
        rw,Kw = ∫(B'⋅flux(T(t),B(t)) + T⋅source(T(t),B(t));weight=w,threads=1)
        @test rp.a ≈ rw.a
        @test Kp.A ≈ Kw.A
        @test Potential(abs2)(3.0) == 9.0
        @test_throws ArgumentError ∫(Potential(s -> [s])(T(t));threads=1)
    end
end

@testset "Nonlinear DSL" begin
    @test Nonlinear(x -> x^2)(3.0) == 9.0

    with_test_gmsh() do
        structured_rect_mesh(n=2, order=1)
        T = Field([Material("body")]; type=:ScalarField, dim=2, fieldName=:t)
        t = scalarField(T, "body", (x,y,z)->0.2+x+y)
        v = scalarField(T, "body", (x,y,z)->0.5+x-2y)
        c = ScalarField(T, "body", (x,y,z)->1+x)
        A₁ = [c 0.3; -0.2 1.5]
        A₂ = [0.1; -0.4;;]
        D = [2.0 0.7; -0.1 3.0]
        B = A₁ ⋅ Grad(T) + A₂ ⋅ T
        σ = Nonlinear(g -> D*g)
        for gauss in (:full, :reduced, 1)
            K0 = ∫(B' ⋅ D ⋅ B; Ω="body", gauss, weight=c, threads=1)
            r, K = ∫(B' ⋅ σ(B(t)); Ω="body", gauss, weight=c, threads=1)
            @test K.A ≈ K0.A
            @test r.a ≈ (K0*t).a
        end

        # Known matrix-chain factors can also follow the test operator.
        r, K = ∫(B' ⋅ D ⋅ Nonlinear(identity)(B(t)); threads=1)
        K0 = ∫(B' ⋅ D ⋅ B; threads=1)
        @test K.A ≈ K0.A
        @test r.a ≈ (K0*t).a

        # A spatially varying supplied coefficient is held fixed by AD.
        q = Nonlinear((g,C) -> C*g)
        r, K = ∫(Grad(T)' ⋅ q(Grad(T)(t), A₁); threads=1)
        K0 = ∫(Grad(T) ⋅ A₁ ⋅ Grad(T); threads=1)
        @test K.A ≈ K0.A
        @test r.a ≈ (K0*t).a

        # Two inputs: temperature-dependent diffusion, nonsymmetric tangent.
        q = Nonlinear((s,g) -> (1+s^2)*g)
        form(t) = Grad(T)' ⋅ q(T(t), Grad(T)(t))
        r, K = ∫(form(t); threads=1)
        rp, _ = ∫(form(t+1e-6*v); threads=1)
        rm, _ = ∫(form(t-1e-6*v); threads=1)
        @test (rp.a-rm.a)/(2e-6) ≈ (K*v).a rtol=1e-7
        @test norm(K.A-K.A') > 1e-3
        rt, Kt = ∫(form(t); threads=:auto)
        @test rt.a ≈ r.a
        @test Kt.A ≈ K.A

        # Boundary mass form and scalar output.
        β = Nonlinear(s -> s)
        r, K = ∫(T ⋅ β(T(t)); Γ="right", threads=1)
        K0 = ∫(T ⋅ T; Γ="right", threads=1)
        @test K.A ≈ K0.A
        @test r.a ≈ (K0*t).a

        # Explicit Newton correction with the unchanged linear solver.
        support = [BoundaryCondition("left"; field=T, t=0.0)]
        free = freeDoFs(T, support)
        f = ∫(T ⋅ 0.5; Γ="right")
        u = scalarField(T,"body",0.0)
        for _ in 1:15
            r, K = ∫(form(u); threads=1)
            R = f-r
            norm(R.a[free]) < 1e-10 && break
            u = u + solveField(K, R; support)
        end
        r, _ = ∫(form(u); threads=1)
        @test norm((f-r).a[free]) < 1e-10

        @test_throws ArgumentError Grad(T)(ScalarField(T,"body",1.0))
        @test_throws ArgumentError ∫(Grad(T)' ⋅ q(T(t), Grad(T)(v)); threads=1)
        @test_throws DimensionMismatch ∫(Grad(T)' ⋅ β(T(t)); threads=1)
        @test_throws ArgumentError ∫(form(t); gauss=:gll, threads=1)
    end

    with_test_gmsh() do
        structured_box_mesh(n=1, order=1)
        mat = Material("body")
        U = Field([mat]; type=:VectorField, dim=3, fieldName=:u)
        u = vectorField(U,"body",[(x,y,z)->0.1*x, (x,y,z)->0.2*y, (x,y,z)->0.3*z])
        B = SymGrad(U)
        D₀ = D(:Solid, mat)
        f = Nonlinear(e -> D₀*e)
        r,K = ∫(B' ⋅ f(B(u)); threads=1)
        K0 = ∫(B ⋅ D₀ ⋅ B; threads=1)
        @test K.A ≈ K0.A
        @test r.a ≈ (K0*u).a

        f = Nonlinear(e -> D₀*e + 250.0*dot(e,e)*e)
        form(u) = B' ⋅ f(B(u))
        v = vectorField(U,"body",[(x,y,z)->y+z, (x,y,z)->x-z, (x,y,z)->x+y])
        r,K = ∫(form(u); threads=1)
        rp,_ = ∫(form(u+1e-6*v); threads=1)
        rm,_ = ∫(form(u-1e-6*v); threads=1)
        @test (rp.a-rm.a)/(2e-6) ≈ (K*v).a rtol=1e-7

        P = Field([mat]; type=:TensorField, dim=3)
        p = tensorField(P,"body",[1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0])
        f = Nonlinear(x -> x)
        r,K = ∫(P ⋅ f(P(p)); threads=1)
        K0 = ∫(P ⋅ P; threads=1)
        @test K.A ≈ K0.A
        @test r.a ≈ (K0*p).a
        f = Nonlinear(x -> reshape(x,3,3))
        r,K = ∫(P ⋅ f(P(p)); threads=1)
        @test K.A ≈ K0.A
        @test r.a ≈ (K0*p).a
        @test_throws ArgumentError B(p)
    end
end
