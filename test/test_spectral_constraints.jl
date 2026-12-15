@testset "Spectral periodic traces" begin
    for (dim, reducedOrder) in ((2, false), (2, true), (3, false))
        with_test_gmsh() do
            if dim == 2
                structured_rect_mesh(n=2, order=3)
            else
                structured_box_mesh(n=1, order=3)
                # The two faces are translated and rotated by 90 degrees.
                gmsh.model.mesh.setPeriodic(2, [2], [1],
                    [1.,0.,0.,1., 0.,0.,-1.,1., 0.,1.,0.,0., 0.,0.,0.,1.])
            end
            P = Field([Material("body")]; type=:ScalarField, dim, fieldName=:p,
                      basis=:spectral, reducedOrder)
            mpc = [MPC(master="left", slave="right", field=P)]
            rep = LowLevelFEM.mpcRepresentativeMap(P, mpc)
            slave = findall(i -> rep[i] != i, eachindex(rep))
            @test length(slave) == (dim == 2 ? 7 : 16)
            T, R = LowLevelFEM.field_transformation(P, mpc)
            @test R * T ≈ I atol=1e-12
            @test T[slave, :] ≈ T[rep[slave], :] atol=1e-12

            trace(x,y,z) = 1 + (y-0.5)^2 + (dim == 3 ? (z-0.5)^2 : 0.0)
            support = [BoundaryCondition("right"; field=P, p=trace)]
            exact = scalarField(P, "body", (x,y,z)->trace(x,y,z)+x*(1-x))
            K, M = ∫(Grad(P) ⋅ Grad(P)), ∫(P ⋅ P)
            @test solveField(K, K*exact; support, mpc).a ≈ exact.a atol=1e-11

            # Compute the admissible space independently in the nodal basis.
            B = reducedOrder ? first(reductionMatrices(P)) : sparse(I, ndofs(P), ndofs(P))
            fixed = constrainedDoFs(P, support)
            N = B * nullspace(Matrix([B[slave, :] - B[rep[slave], :]; B[fixed, :]]))
            prepared = LowLevelFEM.prepare_eigen_system(K, M; support, mpc)
            @test length(prepared.free) == size(N, 2)
            expected = eigvals(Symmetric(N' * K.A * N), Symmetric(N' * M.A * N))[1:3]
            modes = solveEigen(K, M; n=3, support, mpc, solver=:direct)
            @test modes.t ≈ expected rtol=1e-10
            @test norm(modes.a[fixed, :], Inf) < 1e-11
            @test norm(modes.a[slave, :] - modes.a[rep[slave], :], Inf) < 1e-11
            if !reducedOrder
                mass = T' * M.A * T
                @test mass ≈ Diagonal(diag(mass)) atol=1e-12
            end
            zero_field = scalarField(P, "body", 0.0)
            p = LowLevelFEM.prepare_transient_system(K, M, nothing, zero_field,
                zero_field, zero_field, 2, 0.01; mpc)
            @test isdiag(p.M) == !reducedOrder
            Mfull = ∫(P ⋅ P; gauss=:full)
            p = LowLevelFEM.prepare_transient_system(K, Mfull, nothing, zero_field,
                zero_field, zero_field, 2, 0.01; mpc)
            @test !isdiag(p.M)
        end
    end
end

@testset "High-order quadrilateral Dirichlet traces" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=8)
        exact(x, y, z) = sinpi(x) * sinh(π*y) / sinh(π)
        sides = ("left", "right", "bottom", "top")

        function laplace_problem(basis)
            P = Field([Material("body")]; type=:ScalarField, dim=2, fieldName=:p, basis)
            K = Symmetric(∫(Grad(P) ⋅ Grad(P); gauss=:full))
            f = ∫(P ⋅ 0.0; gauss=:full)
            support = [BoundaryCondition(side; field=P, p=exact) for side in sides]
            return P, solveField(K, f; support), support
        end

        P, sem, support = laplace_problem(:spectral)
        _, fem, _ = laplace_problem(:lagrange)
        T, R = spectralTransformation(P)
        fixed = constrainedDoFs(P, support)
        prescribed = scalarField(P, "body", exact).a
        free_r, fixed_r, _ = LowLevelFEM.reduced_bc_data(R, fixed, vec(prescribed))

        @test length(fixed_r) == length(fixed) == 64
        @test nnz(T[fixed, free_r]) == 0
        @test sem.a[fixed] ≈ prescribed[fixed] atol=1e-13
        @test sem.a ≈ fem.a atol=1e-10
    end
end

# Reference a pre-existing interior Gmsh node from a physical point element.
function spectral_constraint_point(name, node)
    entity = gmsh.model.addDiscreteEntity(0)
    gmsh.model.mesh.addElementsByType(entity, 15, Int[], [node])
    gmsh.model.addPhysicalGroup(0, [entity], -1, name)
end

@testset "Spectral Dirichlet at a non-GLL node" begin
    with_test_gmsh() do
        line_mesh(n=1, order=3)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        node = Int(tags[argmin(abs.(xyz[1:3:end] .- 1/3))])
        spectral_constraint_point("pin", node)
        P = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:p, basis=:spectral)
        support = [BoundaryCondition("pin"; field=P, p=2.0)]
        @test constrainedDoFs(P, support) == [node]
        T, R = spectralTransformation(P)
        @test nnz(R[:, node]) > 1
        K, M = ∫(Grad(P) ⋅ Grad(P)) + ∫(P ⋅ P), ∫(P ⋅ P)
        exact = scalarField(P, "body", (x,y,z)->2+x-1/3)
        @test solveField(K, K*exact; support).a ≈ exact.a atol=1e-12
        modes = solveEigen(K, M; n=3, support, solver=:direct)
        free = setdiff(1:ndofs(P), [node])
        @test modes.t ≈ eigvals(Symmetric(Matrix(K.A[free,free])),
                                 Symmetric(Matrix(M.A[free,free]))) rtol=1e-11
        @test norm(modes.a[node, :]) < 1e-12

        n, dt = 7, 0.005
        t = collect(0:n-1) * dt
        history = vec(exact.a) * (1 .+ t)'
        support_t = [BoundaryCondition("pin"; field=P, p=(x,y,z,t)->2(1+t))]
        for method in (HHT, CDM)
            rhs = LowLevelFEM._transient_field(P, K.A * history, t)
            u, _ = method(K, M, rhs, exact, exact, n, dt; support=support_t)
            @test u.a ≈ history atol=1e-11
        end
        rhs = LowLevelFEM._transient_field(P, K.A * history .+ M.A * exact.a, t)
        @test FDM(K, M, rhs, exact, n, dt; support=support_t).a ≈ history atol=1e-11

        # An isolated equality between noncollocated nodal points exercises
        # the generic MPC elimination rather than matching entire traces.
        mpc = [MPC(master="left", slave="pin", field=P)]
        tied_exact = scalarField(P, "body", (x,y,z)->1+x*(x-1/3))
        bc = [BoundaryCondition("pin"; field=P, p=1.0)]
        u = solveField(K, K*tied_exact; support=bc, mpc)
        @test u.a ≈ tied_exact.a atol=1e-12
    end
end
