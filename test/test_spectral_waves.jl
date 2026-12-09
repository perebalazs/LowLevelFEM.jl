@testset "Spectral axial frequencies converge to the rod solution" begin
    c = 2.0
    for order in (3, 4)
        errors = Float64[]
        for n in (4, 8)
            with_test_gmsh() do
                line_mesh(; n, order)
                U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u,
                          basis=:spectral)
                K = ∫(Grad(U) ⋅ c^2 ⋅ Grad(U))
                M = ∫(U ⋅ U)
                support = [BoundaryCondition(side; field=U, u=0.0) for side in ("left", "right")]
                λ, _ = solveEigen(K, M; n=3, support, solver=:direct, output=:raw)
                exact = c*π .* (1:3)
                push!(errors, maximum(abs.(sqrt.(real.(λ)) ./ exact .- 1)))
            end
        end
        @test errors[1] < 5e-4
        @test errors[2] < errors[1] / 2^(2order-2)
    end
end

@testset "Spectral time-step convergence on an assembled mode" begin
    with_test_gmsh() do
        line_mesh(n=4, order=3)
        U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis=:spectral)
        K, M = ∫(Grad(U) ⋅ Grad(U)), ∫(U ⋅ U)
        support = [BoundaryCondition(side; field=U, u=0.0) for side in ("left", "right")]
        mode = solveEigen(K, M; n=1, support, solver=:direct)
        λ = eigenValue(mode)
        ω = sqrt(λ)
        f = scalarField(U, "body", 0.0)
        t_end = 0.7/ω
        u_exact = cos(ω*t_end) * vec(mode.a)
        v_exact = -ω*sin(ω*t_end) * vec(mode.a)
        for method in (CDM, HHT)
            uerr, verr = Float64[], Float64[]
            options = method === CDM ? (; velocityScheme=:central) : (; α=0.0)
            for steps in (16, 32, 64)
                u, v = method(K, M, f, mode, f, steps+1, t_end/steps; support, options...)
                push!(uerr, relerr(u.a[:,end], u_exact))
                push!(verr, relerr(v.a[:,end], v_exact))
            end
            @test all(3.6 .< uerr[1:2] ./ uerr[2:3] .< 4.4)
            @test all(3.6 .< verr[1:2] ./ verr[2:3] .< 4.4)
        end

        # The same spatial eigenmode decays exponentially in the heat equation.
        t_end = 0.7/λ
        exact = exp(-λ*t_end) * vec(mode.a)
        errors = map((16, 32, 64)) do steps
            u = FDM(K, M, f, mode, steps+1, t_end/steps; support)
            relerr(u.a[:,end], exact)
        end
        @test all(3.6 .< errors[1:2] ./ errors[2:3] .< 4.4)
    end
end

@testset "Traveling wave on a periodic spectral rod" begin
    with_test_gmsh() do
        line_mesh(n=8, order=4)
        U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis=:spectral)
        E, ρ = 4.0, 1.0
        c = sqrt(E/ρ)
        K, M = ∫(Grad(U) ⋅ E ⋅ Grad(U)), ∫(U ⋅ ρ ⋅ U)
        u0 = scalarField(U, "body", (x,y,z)->sinpi(2x))
        v0 = scalarField(U, "body", (x,y,z)->-2π*c*cospi(2x))
        f = scalarField(U, "body", 0.0)
        mpc = [MPC(master="left", slave="right", field=U)]
        n, dt = 251, 0.0005
        u, v = CDM(K, M, f, u0, v0, n, dt; mpc, velocityScheme=:central)
        t = u.t[end]
        for x in (0.03, 0.27, 0.49, 0.71, 0.97)
            @test probe(u, x, 0, 0; step=n) ≈ sinpi(2*(x-c*t)) atol=5e-5
            @test probe(v, x, 0, 0; step=n) ≈ -2π*c*cospi(2*(x-c*t)) atol=5e-4
        end
        @test probe(u, "left"; step=n) ≈ probe(u, "right"; step=n) atol=1e-12
        energy(j) = (dot(v.a[:,j], M.A*v.a[:,j]) + dot(u.a[:,j], K.A*u.a[:,j]))/2
        @test energy(n) ≈ energy(1) rtol=5e-5
    end
end
