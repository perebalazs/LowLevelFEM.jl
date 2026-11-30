using ForwardDiff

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
