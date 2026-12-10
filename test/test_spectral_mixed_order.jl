using ForwardDiff

@testset "Reduced spectral transformations" begin
    with_test_gmsh() do
        line_mesh(n=2, order=1)
        @test_throws ArgumentError Field([Material("body")]; type=:ScalarField, dim=1,
                                         basis=:spectral, reducedOrder=true)
    end

    with_test_gmsh() do
        line_mesh(n=2, order=3)
        P = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:p,
                  basis=:spectral, reducedOrder=true)
        sem = spectralTransformation(P; details=true, check=true)
        @test size(sem.T) == (7, 5)
        @test sem.R * sem.T ≈ I atol=1e-12

        # A quadratic solution with nonzero essential and natural data.
        K = ∫(Grad(P) ⋅ Grad(P))
        f = ∫(P ⋅ (-2.0)) + ∫(P ⋅ 2.0; Γ="right")
        support = [BoundaryCondition("left"; field=P, p=1.0)]
        u = solveField(K, f; support)
        exact = scalarField(P, "body", (x, y, z) -> 1 + x^2)
        @test u.a ≈ exact.a atol=1e-12
    end

    with_test_gmsh() do
        map_position = spectral_hex_pair(4; curved=true)
        P = Field([Material("body")]; type=:ScalarField, dim=3,
                  basis=:spectral, reducedOrder=true)
        sem = spectralTransformation(P; details=true, check=true)
        @test sem.order == 3
        @test sem.ξ_gll ≈ [-1, -1/sqrt(5), 1/sqrt(5), 1] atol=1e-12
        @test size(sem.T) == (225, 112)
        @test sem.R * sem.T ≈ I atol=1e-12
        Tlag, Rlag = reductionMatrices(P)
        @test norm(Tlag * (Rlag * sem.T) - sem.T, Inf) < 1e-12

        left, right = reshape.(sem.spectral_connectivity, Ref((4, 4, 4)))
        @test left[end, :, :] == permutedims(reverse(right[:, 1, :]; dims=(1, 2)))
        @test length(intersect(left, right)) == 16
        expected = zeros(size(sem.spectral_coordinates))
        for (e, conn) in enumerate(sem.spectral_connectivity)
            for (q, (i, j, k)) in enumerate(Tuple.(CartesianIndices((4, 4, 4))))
                r, s, t = (1 .+ sem.ξ_gll[[i, j, k]]) ./ 2
                x, y, z = e == 1 ? (r, s, t) : (1+s, 1-t, 1-r)
                expected[conn[q], :] .= map_position(x, y, z)
            end
        end
        @test sem.spectral_coordinates ≈ expected atol=1e-12
    end
end

@testset "Lazy SEM mixed order" begin
    for order in (2, 3)
        @testset "Q$order/Q$(order-1)" begin
            with_test_gmsh() do
                structured_rect_mesh(n=2; order)
                mat = Material("body")
                H = Field([mat]; type=:ScalarField, dim=2, basis=:spectral)
                P = Field([mat]; type=:ScalarField, dim=2, fieldName=:p,
                          basis=:spectral, reducedOrder=true)
                sem = spectralTransformation(P; details=true, check=true)
                Th, _ = spectralTransformation(H)
                Tp = sem.T
                @test sem.order == order-1
                @test size(Tp) == ((2order+1)^2, (2order-1)^2)
                @test sem.R * Tp ≈ I atol=1e-12
                exact = scalarField(P, "body", (x, y, z) -> (1+x*y)^(order-1))
                X, Y, _ = eachcol(sem.spectral_coordinates)
                @test vec(sem.R * exact.a) ≈ (1 .+ X.*Y).^(order-1) atol=1e-12
                @test Tp * (sem.R * exact.a) ≈ exact.a atol=1e-12

                # The mesh-order GLL rule integrates the mixed products on
                # this affine mesh, including the noncollocated low-order mass.
                Mp = Tp' * ∫(P ⋅ P).A * Tp
                @test Mp ≈ Tp' * ∫(P ⋅ P; gauss=:full).A * Tp atol=1e-12
                @test norm(Mp - Diagonal(diag(Mp))) > 1e-3
                Mhp = Th' * ∫(H ⋅ P).A * Tp
                @test Mhp ≈ Th' * ∫(H ⋅ P; gauss=:full).A * Tp atol=1e-12
                @test Mhp ≈ (Tp' * ∫(P ⋅ H; assembly=:ijv).A * Th)' atol=1e-12
                @test Th' * ∫(H ⋅ P; Γ="right").A * Tp ≈
                      Th' * ∫(H ⋅ P; Γ="right", gauss=:full).A * Tp atol=1e-12
                samples = nodesToElements(exact)
                @test samples.sampling === :gll
                @test all(block -> length(block) == (order+1)^2, samples.A)
                @test ∫(H ⋅ samples).a ≈ ∫(H ⋅ exact).a atol=1e-12
            end
        end
    end
end

@testset "Lazy SEM mixed hyperelasticity" begin
    for (dim, order) in ((2, 2), (2, 3), (3, 2))
        @testset "$(dim)D Q$order/Q$(order-1)" begin
            with_test_gmsh() do
                sides = ("left", "right", "bottom", "top")
                if dim == 2
                    structured_rect_mesh(n=2; order)
                    fixed = (; ux=0.0, uy=0.0)
                    perturbation = (x,y,z) -> x*(1-x)*y*(1-y)
                else
                    structured_box_mesh(n=1; order)
                    sides = (sides..., "front", "rear")
                    fixed = (; ux=0.0, uy=0.0, uz=0.0)
                    perturbation = (x,y,z) -> x*(1-x)*y*(1-y)*z*(1-z)
                end
                mat = Material("body")
                U = Field([mat]; type=:VectorField, dim, fieldName=:u, basis=:spectral)
                P = Field([mat]; type=:ScalarField, dim, fieldName=:p,
                          basis=:spectral, reducedOrder=true)
                μ, κ = 2.0, 40.0
                function energy(g, p)
                    F = I + reshape(g, dim, dim)'
                    J = det(F)
                    return μ*(sum(abs2, F)-dim)/2 - μ*log(J) + p*(J-1) - p^2/(2κ)
                end
                ψ, G = Potential(energy), Grad(U)
                cache = AssemblyCache()
                assemble(u, p) = ∫(ψ(G(u), P(p)); cache)
                uexact = vectorField(U, "body", [(x,y,z)->0.04x, (x,y,z)->-0.02y, 0.0])
                pexact = scalarField(P, "body", κ*(1.04*0.98-1))
                v = vectorField(U, "body", [perturbation, 0.0, 0.0])
                q = scalarField(P, "body", (x,y,z)->0.3+x*y)
                support = [BoundaryCondition(side; field=U, fixed...) for side in sides]
                f = SystemVector([∫(U ⋅ zeros(dim)), ∫(P ⋅ 0.0)])
                u, p = uexact + 0.05v, pexact + q
                r, K = assemble(u, p)
                re, Ke = ∫(ψ(G(u), P(p)); gauss=:gll, cache)
                @test re.a ≈ r.a atol=1e-12
                @test Ke.A ≈ K.A atol=1e-12
                rp, _ = assemble(u+1e-6*v, p+1e-6*q)
                rm, _ = assemble(u-1e-6*v, p-1e-6*q)
                direction = vcat(vec(v.a), vec(q.a))
                @test vec((rp.a-rm.a)/(2e-6)) ≈ K.A*direction rtol=2e-7

                for _ in 1:4
                    du, dp = solveField(K, f-r; support)
                    u, p = u+du, p+dp
                    r, K = assemble(u, p)
                end
                @test u.a ≈ uexact.a atol=1e-12
                @test p.a ≈ pexact.a atol=1e-10
                prepared = LowLevelFEM.prepare_multifield_system(K, f-r, support)
                @test norm(prepared.B) < 1e-11
            end
        end
    end
end
