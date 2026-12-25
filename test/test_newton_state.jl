using ForwardDiff

@testset "Scaled free residuals ($basis)" for basis in (:lagrange, :spectral)
    with_test_gmsh() do
        structured_rect_mesh(n=1, order=3)
        mat = Material("body")
        U = Field([mat]; type=:ScalarField, fieldName=:u, dim=2, basis, reducedOrder=true)
        Q = Field([mat]; type=:ScalarField, fieldName=:p, dim=2, basis)
        # With one combined norm the enormous first equation hides a
        # non-equilibrated second equation after the first Newton correction.
        A = ∫(Potential(s -> 1e12*(s-1)^2/2)(U))
        B = ∫(Potential(s -> s^2/2+s^4/4-2s)(Q))
        Π = A + B
        mpc = [MPC(master="left", slave="right", field=U, u=true)]
        initial = (scalarField(U,"body",0.), scalarField(Q,"body",0.))
        info = solveField(Π; nonlinear=true, initial, mpc, scaling=:auto, return_info=true)
        u,p = info.solution
        @test all(isapprox.(u.a, 1.))
        @test all(isapprox.(p.a, 1.))
        h = only(info.history)
        @test h.backtracks > 0
        @test h.residual <= 1
        @test all(h.block_residuals .<= h.block_tolerances)
        r0, K0 = δ_δ2(Π)(initial...)
        sys = LowLevelFEM.prepare_multifield_system(K0,r0,BoundaryCondition[]; mpc)
        T1,_ = LowLevelFEM.field_transformation(U,mpc)
        n = size(T1,2)
        @test n < ndofs(U)
        @test h.block_tolerances ≈ 1e-8 .* [norm(sys.B[1:n]),norm(sys.B[n+1:end])]

        # Explicit scales provide reference floors in the equations' own units.
        scales = (1e13, 30.)
        info = solveField(Π; nonlinear=true, initial, mpc, scaling=scales,
                          rtol=(1e-9,1e-10), atol=(0.,1e-8), return_info=true)
        @test only(info.history).block_tolerances ≈ [1e4,1e-8]
        @test all(isapprox.(info.solution[2].a,1.))
        # A zero initial block and prescribed DOFs must not produce NaN.
        support = [BoundaryCondition("left"; field=U, u=1.)]
        zeroed = (scalarField(U,"body",1.), initial[2])
        info = solveField(Π; nonlinear=true, initial=zeroed, support,
                          scaling=:auto, atol=(0.1,1e-10), return_info=true)
        @test first(only(info.history).block_tolerances) == 0.1
        @test all(isfinite, only(info.history).residuals)
        for scaling in (:bad, (1.,), (0.,1.), (1.,Inf), (-1.,1.))
            @test_throws ArgumentError solveField(Π; nonlinear=true, initial, scaling)
        end
        @test_throws ArgumentError solveField(Π; nonlinear=true, scaling=:auto, rtol=(1e-8,))
        @test_throws ArgumentError solveField(Π; nonlinear=true, scaling=:auto, atol=(-1.,0.))

        function mixed(λ,u,p,state)
            r,K = δ_δ2(Π)(u,p)
            return r,K,(count=state.count+1, load=λ)
        end
        (v,q), state = solveField(mixed; nonlinear=true, initial, mpc,
                                   state=(count=0,load=0.), scaling=:auto)
        @test state == (count=1,load=1.)
        @test v.a ≈ u.a && q.a ≈ p.a
    end
end

@testset "Material history, rejected trials and cutbacks" begin
    with_test_gmsh() do
        line_mesh(n=2, order=2)
        U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis=:spectral)
        initial = scalarField(U,"body",0.)
        state = (loads=Float64[], data=ScalarField(U,"body",0.0))
        function update(λ,u,s)
            push!(s.loads, λ)
            s.data.A[1] .+= u.a[1]
            r = copy(u)
            r.a .= u.a .+ u.a.^3 .- 2λ
            K = SystemMatrix(spdiagm(0 => 1 .+ 3vec(u.a).^2), U)
            return r,Symmetric(K),s
        end
        info = solveField(update; nonlinear=true, initial, state, return_info=true)
        @test only(info.history).backtracks == 1
        @test info.state.loads == [1.]
        @test all(info.state.data.A[1] .≈ 1.)
        @test info.state.data.model === U
        @test info.state.data.sampling === :gll
        @test isempty(state.loads) && all(iszero,state.data.A[1])

        # Force rejection after modifying a trial state. A retry should see
        # only previously converged increments, including after a cutback.
        function restricted(λ,u,s)
            previous = isempty(s.loads) ? 0.0 : last(s.loads)
            result = update(λ,u,s)
            λ - previous > 0.5 && u.a[1] > 0 && throw(DomainError(λ))
            return result
        end
        info = solveField(restricted; nonlinear=true, initial, state, line_search=false,
                          return_info=true)
        @test [h.status for h in info.history] == [:invalid_state,:converged,:converged]
        @test info.state.loads == [0.5,1.0]
        @test all(info.solution.a .≈ 1.)
        path, committed = solveField(restricted; nonlinear=true, initial, state,
                                     line_search=false, save_every=2)
        @test path.t == [1.0] # the rejected attempt does not advance the save counter
        @test path.a ≈ info.solution.a
        @test committed.loads == info.state.loads
        @test isempty(state.loads) && all(iszero,state.data.A[1])
        @test_throws NonlinearConvergenceError solveField(restricted; nonlinear=true, initial,
            state, line_search=false, adaptive=false)
        @test isempty(state.loads) && all(iszero,state.data.A[1])
        @test_throws ArgumentError solveField((λ,u,s)->(u,1); nonlinear=true, initial, state)
        @test_throws ArgumentError solveField(update; nonlinear=true, initial, state, maxiter=0)
        # A pure update can reuse the committed data, even at initial equilibrium.
        pure(λ,u,s) = (copy(u),SystemMatrix(spdiagm(0=>ones(ndofs(U))),U),s+λ)
        u,s = solveField(pure; nonlinear=true, initial, state=0., state_copy=identity,
                         scaling=:auto, atol=0., steps=2, adaptive=false)
        @test s == 1.5
        @test all(iszero,u.a)
    end
end
