using ForwardDiff

@testset "Newton, line search and load control" begin
    with_test_gmsh() do
        line_mesh(n=3, order=3)
        U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis=:spectral)
        G = Grad(U)
        cache = AssemblyCache()
        A = ∫(Potential(g -> g - log(1+g))(G); cache)
        W = ∫(Potential(s -> -2s)(U); Γ="right", cache)
        u0 = scalarField(U,"body",0.0)
        exact = scalarField(U,"body",(x,y,z)->0.1-2x/3)
        support = [BoundaryCondition("left"; field=U, u=0.1)]
        initial = scalarField(U,"body",0.1)
        # A full first correction gives a negative stretch. Backtracking
        # must recover, including DomainErrors thrown by assembly workers.
        info = solveField(A - W; support, initial, nonlinear=true, return_info=true)
        @test info.solution.a ≈ exact.a
        @test only(info.history).backtracks >= 1
        @test info.residual < 1e-7
        @test all(diff(only(info.history).residuals) .< 0)
        @test length(only(info.history).residuals) == info.iterations + 1
        @test all(initial.a .== 0.1)

        # Without line search, a cutback must roll back to the last solution.
        info = solveField(A; support, initial, nonlinear=true, work=W, line_search=false,
                          return_info=true)
        @test first(info.history).status == :invalid_state
        @test info.history[2].load == 0.5
        @test last(info.history).load == 1
        @test info.solution.a ≈ exact.a
        @test all(initial.a .== 0.1)
        @test_throws NonlinearConvergenceError solveField(A; support, initial, nonlinear=true,
            work=W, line_search=false, adaptive=false)
        @test_throws NonlinearConvergenceError solveField(A; support, initial, nonlinear=true,
            work=W, line_search=false, min_step=0.6)
        @test_throws NonlinearConvergenceError solveField(A-W; support, initial, nonlinear=true,
            maxiter=1)
        @test_throws ArgumentError solveField(A-W; support, nonlinear=true, steps=3)
        @test_throws ArgumentError solveField(A; support, nonlinear=true, rtol=-1.0)
        @test_throws ArgumentError solveField(A; initial, support, linear=true)

        # Direct weak form, energy callback and load-dependent essential data.
        σ = Nonlinear(g -> 1 - inv(1+g))
        f = ∫(U ⋅ (-2.0); Γ="right")
        function assemble(λ,u)
            r,K = ∫(G' ⋅ σ(G(u)); cache)
            return r-λ*f, K
        end
        a = solveField(assemble; support, initial, nonlinear=true, steps=3)
        b = solveField(λ -> A-λ^2*W; support, initial, nonlinear=true, steps=2)
        @test a.a ≈ exact.a
        @test b.a ≈ exact.a
        prescribed(λ) = [BoundaryCondition("left"; field=U, u=0.0),
                         BoundaryCondition("right"; field=U, u=0.2λ)]
        u = solveField(A; nonlinear=true, initial=u0, support=prescribed, steps=4)
        @test u.a ≈ scalarField(U,"body",(x,y,z)->0.2x).a
        @test_throws ArgumentError solveField((λ,u)->u; initial, nonlinear=true)
        @test_throws ErrorException solveField((λ,u)->error("bad law"); initial, nonlinear=true)
    end
end
