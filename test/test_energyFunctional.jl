using ForwardDiff

@testset "Potential assembly modes" begin
    @test_throws ArgumentError Potential(abs2; mode=:unknown)
    @test_throws ArgumentError Potential(abs2; mode="interactive")
    @test Potential(abs2).mode === :auto
    @test Potential(Potential{Function}(abs2))(3.0) == 9.0
    @test Potential(Base.Fix2(^, 2); mode=:interactive)(3.0) == 9.0

    with_test_gmsh() do
        line_mesh(n=2, order=2)
        U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u)
        G = Grad(U)
        u = scalarField(U, "body", (x,y,z) -> x/2)
        support = [BoundaryCondition("left"; field=U, u=0.0)]
        W = ∫(Potential(identity; mode=:interactive)(U); Γ="right", threads=1)

        # ForwardDiff tags reflect the callable type used by the assembly.
        # Observe it without relying on timings or the internal tag layout.
        seen = Ref{Any}()
        law(g) = (seen[] = typeof(g); g^2/2 + g^4/4)
        direct, stepped = Dict{Symbol,Type}(), Dict{Symbol,Type}()
        for mode in (:auto, :interactive, :production)
            ψ = Potential(law; mode)
            Π = ∫(ψ(G); threads=1)
            E, r, K = variations(Π, u)
            direct[mode] = seen[]
            @test E ≈ ψ(0.5)
            @test δ(Π)(u).a ≈ r.a
            @test δ2(Π)(u).A ≈ K.A
            rr, KK = ∫(ψ(G(u)); threads=1)
            @test seen[] === direct[mode]
            @test rr.a ≈ r.a
            @test KK.A ≈ K.A
            v = solveField(Π; nonlinear=true, support, steps=2, work=0.625*W)
            stepped[mode] = seen[]
            @test v.a ≈ u.a
            δ_δ2(Π)(u)
            @test seen[] === direct[mode]
        end
        @test direct[:auto] === direct[:interactive] === stepped[:interactive]
        @test stepped[:auto] === stepped[:production] === direct[:production]
        @test direct[:interactive] !== direct[:production]
    end
end

@testset "Single-field energy functionals ($basis)" for basis in (:lagrange, :spectral)
    @testset "Axial rod and prescribed displacement" begin
        with_test_gmsh() do
            L, EA, F, a = 2.0, 100.0, 5.0, 0.1
            line_mesh(lx=L, n=3, order=3)
            U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis)
            G = Grad(U)
            ψ = Potential(g -> EA*g^2/2)
            work = Potential(s -> F*s)
            cache = AssemblyCache()
            strain = ∫(ψ(G); Ω="body", cache, quadratic=true)
            load = ∫(work(U); Γ="right", cache, quadratic=true)
            Π = strain - load
            exact = scalarField(U, "body", (x,y,z) -> a + F*x/EA)
            support = [BoundaryCondition("left"; field=U, u=a)]
            @test isempty(cache.geometry)
            @test Π(exact) ≈ -F*a - F^2*L/(2EA)
            @test (2*strain - load*2)(exact) ≈ 2Π(exact)
            @test (-Π)(exact) ≈ -Π(exact)
            @test norm(δ(Π)(exact).a[freeDoFs(U, support)]) < 1e-10
            @test isempty(cache.patterns) # energy and gradient need no CSC storage
            K = ∫(G ⋅ EA ⋅ G)
            f = ∫(U ⋅ F; Γ="right")
            @test δ2(Π)(exact).A ≈ K.A
            @test δ²(Π)(exact).A ≈ K.A
            @test δ(δ(Π))(exact).A ≈ K.A
            @test solveField(Π; support).a ≈ exact.a
            @test solveField(Π; support).a ≈ solveField(K, f; support).a
            plain = ∫(ψ(G); Ω="body") - ∫(work(U); Γ="right")
            @test solveField(plain; support).a ≈ exact.a
            @test solveField(plain; support, nonlinear=false).a ≈ exact.a
            @test_throws ArgumentError solveField(plain; support, linear=false)
            @test_throws ArgumentError solveField(plain; support, linear=true, nonlinear=true)
            @test_throws ArgumentError solveField(strain; support, work=load)
            @test_throws ArgumentError Π(ScalarField(U, "body", 1.0))
            V = Field([Material("body")]; type=:ScalarField, dim=1, basis)
            @test_throws ArgumentError Π(scalarField(V, "body", 0.0))
            @test_throws ArgumentError (Π + ∫(work(V)))(exact)
            @test_throws ArgumentError Potential(identity)(Id(U) + Id(V))
            @test_throws ArgumentError Potential(*)(G, G(exact))
        end
    end

    @testset "Poisson and directional derivatives" begin
        with_test_gmsh() do
            structured_rect_mesh(n=2, order=3)
            U = Field([Material("body")]; type=:ScalarField, dim=2, fieldName=:u, basis)
            G = Grad(U)
            cache = AssemblyCache()
            ψ = Potential((s,g) -> sum(abs2,g)/2 - 2s)
            φ = Potential(s -> -s)
            body = ∫(ψ(U,G); Ω="body", cache)
            Π = body + ∫(φ(U); Γ="right", cache)
            support = [BoundaryCondition("left"; field=U, u=1.0)]
            exact = scalarField(U, "body", (x,y,z) -> 1 + 3x - x^2)
            Kw = ∫(G ⋅ G)
            f = ∫(U ⋅ 2.0) + ∫(U ⋅ 1.0; Γ="right")
            u = solveField(Π; linear=true, support)
            @test u.a ≈ exact.a
            @test u.a ≈ solveField(Kw, f; support).a

            u = scalarField(U, "body", (x,y,z) -> x^2 + x*y + y^3)
            v = scalarField(U, "body", (x,y,z) -> 1 + 2y - x^3)
            r0, K0 = ∫(ψ(U(u),G(u)); Ω="body", threads=1)
            r, K = δ_δ2(body)(u)
            @test r.a ≈ r0.a
            @test K.A ≈ K0.A
            @test K.A ≈ Kw.A
            @test δ(Π)(u).a ≈ (Kw*u - f).a

            # Selective integration, fixed coefficient and a mixed value/gradient term.
            c = scalarField(U, "body", (x,y,z) -> 1 + x)
            χ = Potential((s,g,b) -> b*(s + g[1])^2/2)
            extra = ∫(χ(U,G,c); gauss=:reduced, cache, threads=1)
            Π = Π + 0.3*extra
            E, r, K = variations(Π, u)
            @test E ≈ Π(u)
            @test r.a ≈ δ(Π)(u).a
            @test K.A ≈ δ2(Π)(u).A
            @test K.A ≈ K.A'
            B = [1.0 0.0] ⋅ G + Id(U)
            @test K.A ≈ Kw.A + 0.3*∫(B' ⋅ c ⋅ B; gauss=:reduced).A
            h = 1e-5
            up, um = u + h*v, u - h*v
            @test (Π(up)-Π(um))/(2h) ≈ dot(r.a,v.a) rtol=1e-8
            @test (δ(Π)(up).a-δ(Π)(um).a)/(2h) ≈ (K*v).a rtol=1e-8
        end
    end

    @testset "Plane stress, MPCs and local axes" begin
        with_test_gmsh() do
            structured_rect_mesh(n=2, order=3)
            mat = Material("body"; E=120.0, ν=0.25)
            U = Field([mat]; type=:VectorField, dim=2, fieldName=:u, basis)
            C = D(:PlaneStress, mat)
            B = SymGrad(U)
            ψ = Potential(e -> dot(e, C*e)/2)
            φ = Potential(u -> -2u[1] + u[2])
            Π = ∫(ψ(B); Ω="body") + ∫(φ(U); Γ="right")
            K = ∫(B ⋅ C ⋅ B)
            f = ∫(U ⋅ [2., -1.]; Γ="right")
            support = [BoundaryCondition("left"; field=U, ux=0.01, uy=0.0)]
            coordSys = [CoordinateSystem(VectorField(U, "body", [0.6, 0.8, 0.0]))]
            mpc = [MPC(master="left", slave="right", field=U, ux=false, uy=true)]
            ref = solveField(K, Global(f); support, coordSys, mpc)
            u = solveField(Π; support, coordSys, mpc)
            @test u.a ≈ ref.a
            @test solveField(Π; nonlinear=true, support, coordSys, mpc).a ≈ ref.a
            E, r, Kp = variations(Π, u)
            @test Kp.A ≈ K.A
            @test r.a ≈ (K*u - f).a
            @test E ≈ dot(u.a,(K*u).a)/2 - dot(u.a,f.a)
        end
    end
end

@testset "Energy evaluation and AD work per quadrature point" begin
    with_test_gmsh() do
        line_mesh(n=2, order=1)
        U = Field([Material("body")]; type=:ScalarField, dim=1)
        u = scalarField(U, "body", (x,y,z) -> x)
        calls = Int[]
        ψ = Potential() do g
            depth = g isa ForwardDiff.Dual ? (ForwardDiff.value(g) isa ForwardDiff.Dual ? 2 : 1) : 0
            push!(calls, depth)
            g^2/2
        end
        Π = ∫(ψ(Grad(U)); threads=1)
        @test isempty(calls)
        @test Π(u) ≈ 0.5
        points = length(calls)
        @test points > 0 && all(iszero, calls)
        empty!(calls)
        δ(Π)(u)
        @test calls == fill(1, points)
        empty!(calls)
        E, r, K = variations(Π, u)
        @test E ≈ 0.5
        @test calls == fill(2, points)
    end
end

@testset "Reuse of pointwise potential derivatives" begin
    # Exercise multiple chunks, changes of state and a constant Hessian offset.
    n = 17
    density(z) = 2.0 + sum(sin, z) + z[1]^2*z[end] + sum(z)^2
    slot = LowLevelFEM._NLVectorSlot(1:n, nothing)
    point = LowLevelFEM._NLPotentialFunction(density, (slot,))
    x = collect(range(-0.2, 0.3; length=n))
    ws = LowLevelFEM._nonlinear_ad_workspace(point, x)
    for z in (x, -2x, zero(x), x)
        E, g, H = LowLevelFEM._potential_variations!(ws, point, z)
        @test E ≈ density(z)
        @test g ≈ ForwardDiff.gradient(density, z)
        @test H ≈ ForwardDiff.hessian(density, z)
    end
end

@testset "Axisymmetric potential with interleaved fixed coefficients" begin
    with_test_gmsh() do
        structured_rect_mesh(n=3, order=1)
        mat = Material("body")
        U = Field([mat]; type=:VectorField, dim=2, fieldName=:u)
        R = ScalarField(U, "body", (x,y,z) -> x)
        u = vectorField(U, "body", [(x,y,z) -> x*(1+y), (x,y,z) -> x-2y])
        Kref = stiffnessMatrix(Problem([mat]; type=:AxiSymmetric))
        C = ConstitutiveMatrix(:Axisymmetric, mat)
        # Keep Vector dispatch, with distinct buffers for the two operators.
        function density(g::Vector, r, v::Vector, scale)
            e = [g[1], g[4], v[1]/r, g[2]+g[3]]
            return scale*r*dot(e,C,e)
        end
        for mode in (:auto, :production)
            ψ = Potential(density; mode)
            Π = ∫(ψ(Grad(U), R, U, π); threads=:auto, cache=AssemblyCache())
            E, f, K = variations(Π, u)
            @test all(isfinite, nonzeros(K.A))
            @test K.A ≈ Kref.A
            @test f.a ≈ Kref.A*u.a
            @test E ≈ dot(u.a,f.a)/2
            @test Π(u) ≈ E
            @test δ(Π)(u).a ≈ f.a
            @test δ²(Π)(u).A ≈ K.A
        end
    end
end
