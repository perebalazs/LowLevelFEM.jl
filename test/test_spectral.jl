using ForwardDiff

@testset "Lazy SEM weak-form quadrature" begin
    for dim in (1, 2), order in (3, 4)
        @testset "Dimension $dim, order $order" begin
            with_test_gmsh() do
                if dim == 1
                    line_mesh(n=2; order)
                else
                    structured_rect_mesh(n=2; order)
                end
                mat = Material("body")
                P = Field([mat]; type=:ScalarField, fieldName=:p, dim, basis=:spectral)
                L = Field([mat]; type=:ScalarField, fieldName=:p, dim)
                sem = spectralTransformation(P; details=true, check=true)
                @test sem.R * sem.T ≈ I atol=1e-12

                u = scalarField(P, "body", (x, y, z) -> x + y)
                xsem, ysem = sem.spectral_coordinates[:, 1], sem.spectral_coordinates[:, 2]
                @test vec(sem.R * u.a) ≈ xsem + ysem atol=1e-12
                @test sem.T * (sem.R * u.a) ≈ u.a atol=1e-12

                form = P ⋅ P
                M = ∫(form; Ω="body")
                @test M.A ≈ ∫(form; Ω="body", gauss=:gll, threads=1).A atol=1e-12
                @test M.A ≈ ∫(Id(P), Id(P); Ω="body").A atol=1e-12
                @test M.A ≈ ∫(form; Ω="body", assembly=:ijv).A atol=1e-12
                Mfull = ∫(form; gauss=:full)
                @test Mfull.A ≈ ∫(form; gauss="Gauss$(2order+1)").A atol=1e-12
                @test Mfull.A ≈ ∫(L ⋅ L).A atol=1e-12
                @test ∫(form; gauss=:reduced).A ≈ ∫(L ⋅ L; gauss=:reduced).A atol=1e-12
                @test ∫(form; gauss=2).A ≈ ∫(L ⋅ L; gauss=2).A atol=1e-12
                @test norm(M.A - Mfull.A) > 1e-3

                # Direct collocated SEM mass on an affine mesh, using the
                # analytical GLL weights and the known element Jacobian.
                w1 = order == 3 ? [1/6, 5/6, 5/6, 1/6] : [1/10, 49/90, 32/45, 49/90, 1/10]
                wloc = dim == 1 ? w1 : kron(w1, w1)
                expected = zeros(sem.spectral_dofs)
                for conn in sem.spectral_connectivity
                    expected[conn] .+= wloc ./ 4^dim
                end
                @test sem.T' * M.A * sem.T ≈ Diagonal(expected) atol=1e-12
                @test all(>(0), expected)
                @test sum(expected) ≈ 1

                cf = scalarField(P, "body", (x, y, z) -> 1 + x + y)
                w = scalarField(P, "body", (x, y, z) -> 2 + x)
                onesfield = scalarField(P, "body", 1.0)
                coef_mass = P ⋅ cf ⋅ P
                cache = AssemblyCache()
                for domain in ((; Ω="body"), (; Γ="right"))
                    Kc = ∫(coef_mass; domain..., weight=w, cache)
                    @test Kc.A ≈ ∫(coef_mass; domain..., weight=w, assembly=:ijv).A atol=1e-12
                    f = ∫(P ⋅ cf; domain..., weight=w, cache)
                    @test f.a ≈ (Kc * onesfield).a atol=1e-12
                    @test f.a ≈ ∫(P ⋅ cf; domain..., weight=w, gauss=:gll, threads=1).a atol=1e-12
                    r, K = ∫(Potential((s, c) -> c*s^2/2)(P(u), cf); domain..., weight=w, cache)
                    @test K.A ≈ Kc.A atol=1e-12
                    @test r.a ≈ (Kc*u).a atol=1e-12
                end
                @test sum(∫(P ⋅ cf; Γ="right", weight=w).a) ≈ (dim == 1 ? 6.0 : 7.5)
                f1, f2 = P ⋅ cf, P ⋅ 1.0
                @test ∫(2.0*f1 + 3.0*f2; weight=w).a ≈
                      2∫(f1; weight=w).a + 3∫(f2; weight=w).a atol=1e-12

                G = Grad(P)
                C = reshape(collect(1.0:dim), dim, 1)
                B = G + C ⋅ P
                @test ∫(B' ⋅ B; cache).A ≈ ∫(B' ⋅ B; gauss=:gll, assembly=:ijv).A atol=1e-11
                @test ∫((full(G) + full(C ⋅ P))' ⋅ B).A ≈ ∫(B' ⋅ B; gauss=:full).A atol=1e-11
                @test ∫(G ⋅ G + 2.0*form; cache).A ≈ ∫(G ⋅ G).A + 2M.A atol=1e-11
                raw = build_csc_pattern(P, P; Ω="body")
                @test ∫(form; Ω="body", csc_matrix=raw).A === raw
                @test ∫(form; Ω="body", csc_matrix=raw).A ≈ 2M.A atol=1e-12

                # Affine diffusion patch with a nonzero natural flux on the
                # right and constant essential data on the left.
                exact = scalarField(P, "body", (x, y, z) -> 1 + 2x)
                K = ∫(G ⋅ G)
                f = ∫(P ⋅ 2.0; Γ="right")
                support = [BoundaryCondition("left"; field=P, p=1.0)]
                @test solveField(K, f; support).a ≈ exact.a atol=1e-11
            end
        end
    end
end

@testset "Lazy SEM nonlinear response and geometry cache" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=3)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        for (i, tag) in enumerate(tags)
            x, y, z = coords[3i-2:3i]
            gmsh.model.mesh.setNode(tag, [x+0.15x*y, y+0.2x^2, z], Float64[])
        end
        P = Field([Material("body")]; type=:ScalarField, dim=2, basis=:spectral)
        u = scalarField(P, "body", (x, y, z) -> 0.3 + x + y^2)
        v = scalarField(P, "body", (x, y, z) -> 1 - x + 2y)
        c = nodesToElements(scalarField(P, "body", (x, y, z) -> 1 + x); sampling=:lagrange)
        G = Grad(P)
        q = Nonlinear((g, a) -> a * (1 + dot(g, g)) * g)
        ψ = Potential((g, a) -> a * (dot(g, g)/2 + dot(g, g)^2/4))
        response(s) = G' ⋅ q(G(s), c)
        cache = AssemblyCache()
        r, K = ∫(response(u); Ω="body", cache)
        @test length(cache.geometry) == 1
        geometry = only(values(cache.geometry))
        re, Ke = ∫(ψ(G(u), c); Ω="body", gauss=:gll, cache, threads=1)
        @test r.a ≈ re.a atol=1e-11
        @test K.A ≈ Ke.A atol=1e-10
        @test only(values(cache.geometry)) === geometry
        rplus, _ = ∫(response(u+1e-6*v); Ω="body", cache)
        rminus, _ = ∫(response(u-1e-6*v); Ω="body", cache)
        @test (rplus.a-rminus.a)/(2e-6) ≈ (K*v).a rtol=1e-7
        rf, Kf = ∫(response(u); Ω="body", cache, gauss=:full)
        @test length(cache.geometry) == 2
        @test length(cache.patterns) == 1
        @test norm(K.A-Kf.A) > 1e-3
        @test norm(r.a-rf.a) > 1e-6
        @test ∫(response(u); Ω="body", cache)[2].A ≈ K.A atol=1e-11

        # CSC computes the isoparametric mapping locally; IJV uses Gmsh's
        # Jacobians. Both must give the same integrals on this curved mesh.
        @test sum(∫(P ⋅ P).A) ≈ 1 + 0.15/2 - 0.06/3 atol=1e-12
        @test sum(∫(P ⋅ 1.0; Γ="right").a) ≈ hypot(0.15, 1.0) atol=1e-12
        Kc = ∫(G ⋅ c ⋅ G)
        @test Kc.A ≈ ∫(G ⋅ c ⋅ G; assembly=:ijv).A atol=1e-11
    end
end

@testset "Gauss quadrature gives basis-invariant solutions" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=3)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        for (i, tag) in enumerate(tags)
            x, y, z = coords[3i-2:3i]
            gmsh.model.mesh.setNode(tag, [x+0.1x*y, y+0.15x^2, z], Float64[])
        end
        function solve_diffusion(basis)
            P = Field([Material("body")]; type=:ScalarField, fieldName=:p, dim=2, basis)
            G = Grad(P)
            K = ∫(G ⋅ G + P ⋅ P; gauss=:full)
            M = ∫(P ⋅ P; gauss=:full)
            load = scalarField(P, "body", (x,y,z) -> exp(x-y))
            f = ∫(P ⋅ load; gauss=:full)
            support = [BoundaryCondition("left"; field=P, p=(x,y,z)->1+y^2)]
            u = solveField(K, f; support)
            modes = solveEigen(K, M; n=3, support, solver=:direct)
            return u, modes.t
        end
        u, λ = solve_diffusion(:spectral)
        uref, λref = solve_diffusion(:lagrange)
        @test u.a ≈ uref.a atol=1e-11
        @test λ ≈ λref rtol=1e-11
    end
end

# Independent polynomial evaluation in reference coordinates.
function reference_cardinal(nodes, points)
    return [prod((x-nodes[k])/(nodes[j]-nodes[k]) for k in eachindex(nodes) if k != j)
            for x in points, j in eachindex(nodes)]
end

# Two discrete, unit reference blocks. The second uses a proper cube rotation,
# so its interface normal uses a different reference axis and the tangential
# indices are swapped and reversed relative to the first block.
function spectral_hex_pair(order; shift=(1, 0, 0), disconnected=false, curved=false)
    gmsh.model.add("spectral_hex_pair")
    body = gmsh.model.addDiscreteEntity(3)
    et = gmsh.model.mesh.getElementType("Hexahedron", order)
    _, _, _, nn, reference_coordinates, _ = gmsh.model.mesh.getElementProperties(et)
    grid = round.(Int, (reshape(reference_coordinates, 3, Int(nn)) .+ 1) .* (order / 2))
    nodes = Dict{NTuple{3,Int},Int}()
    coordinates = Float64[]
    connectivity = Int[]
    map_position(x, y, z) = curved ? (x+0.08y*z, y+0.04x^2, z+0.10y^2) : (x,y,z)
    for elem in 1:2
        disconnected && empty!(nodes)
        for (i, j, k) in eachcol(grid)
            index = elem == 1 ? (i, j, k) :
                (shift[1]*order+j, (shift[2]+1)*order-k, (shift[3]+1)*order-i)
            tag = get!(nodes, index) do
                point = map_position((index ./ order)...)
                append!(coordinates, point)
                return length(coordinates) ÷ 3
            end
            push!(connectivity, tag)
        end
    end
    gmsh.model.mesh.addNodes(3, body, collect(1:length(coordinates)÷3), coordinates)
    gmsh.model.mesh.addElementsByType(body, et, [1, 2], connectivity)
    gmsh.model.addPhysicalGroup(3, [body], -1, "body")
    return map_position
end

@testset "Lazy SEM complete hexahedra" begin
    for order in (3, 4)
        @testset "Rotated, curved hexahedra, order $order" begin
            with_test_gmsh() do
                map_position = spectral_hex_pair(order; curved=true)
                P = Field([Material("body")]; type=:ScalarField, dim=3, basis=:spectral)
                sem = spectralTransformation(P; details=true, check=true)
                n = order + 1
                @test sem.spectral_dofs == (2n-1)*n^2
                @test sem.R * sem.T ≈ I atol=1e-12
                @test sem.element_tags == [1, 2]

                first_conn, second_conn = reshape.(sem.spectral_connectivity, Ref((n, n, n)))
                @test first_conn[end, :, :] == permutedims(reverse(second_conn[:, 1, :]; dims=(1, 2)))
                @test length(intersect(first_conn, second_conn)) == n^2

                # The exact high-order maps and determinants provide a direct
                # collocated mass reference independent of Gmsh quadrature.
                expected_mass = zeros(sem.spectral_dofs)
                expected_stiffness = zeros(sem.spectral_dofs, sem.spectral_dofs)
                ξ = sem.ξ_gll
                weights = [inv(prod(ξ[i]-ξ[j] for j in eachindex(ξ) if j != i)) for i in eachindex(ξ)]
                Dgll = [i == j ? 0.0 : weights[j]/(weights[i]*(ξ[i]-ξ[j])) for i in 1:n, j in 1:n]
                Dgll[diagind(Dgll)] .= -vec(sum(Dgll; dims=2))
                I1 = Matrix{Float64}(I, n, n)
                derivatives = (kron(I1,I1,Dgll), kron(I1,Dgll,I1), kron(Dgll,I1,I1))
                rotation = [0 1 0; 0 0 -1; -1 0 0]
                w1 = order == 3 ? [1/6, 5/6, 5/6, 1/6] : [1/10, 49/90, 32/45, 49/90, 1/10]
                for (e, conn) in enumerate(sem.spectral_connectivity)
                    for (q, (i, j, k)) in enumerate(Tuple.(CartesianIndices((n, n, n))))
                        r, s, t = (1 .+ ξ[[i, j, k]]) ./ 2
                        x, y, z = e == 1 ? (r, s, t) : (1+s, 1-t, 1-r)
                        @test sem.spectral_coordinates[conn[q], :] ≈ collect(map_position(x, y, z)) atol=1e-12
                        det = 1 - 2*0.08*0.04*x*z + 4*0.08*0.04*0.10*x*y^2
                        weight = w1[i]*w1[j]*w1[k]*det/8
                        expected_mass[conn[q]] += weight
                        jacobian = [1 0.08z 0.08y; 0.08x 1 0; 0 0.2y 1] / 2
                        e == 2 && (jacobian *= rotation)
                        B = jacobian' \ [derivatives[1][q:q,:]; derivatives[2][q:q,:]; derivatives[3][q:q,:]]
                        expected_stiffness[conn, conn] .+= weight .* (B' * B)
                    end
                end

                # The first element owns its restriction rows at the interface.
                et, nodes, _, _ = gmsh.model.mesh.getElement(first(sem.element_tags))
                _, _, _, _, coords, _ = gmsh.model.mesh.getElementProperties(et)
                grid = range(-1.0, 1.0; length=n)
                fem_order = LinearIndices((n,n,n))
                indices = [fem_order[round.(Int, (x .+ 1)*order/2 .+ 1)...]
                           for x in eachcol(reshape(coords, 3, :))]
                to_fem = reference_cardinal(ξ, grid)
                to_gll = reference_cardinal(grid, ξ)
                conn = first(sem.spectral_connectivity)
                @test sem.T[nodes, conn] ≈ kron(to_fem,to_fem,to_fem)[indices,:] atol=1e-12
                @test sem.R[conn, nodes] ≈ kron(to_gll,to_gll,to_gll)[:,indices] atol=1e-12

                u = scalarField(P, "body", (x, y, z) -> 1 + x + 2y - z)
                X, Y, Z = eachcol(sem.spectral_coordinates)
                @test vec(sem.R*u.a) ≈ 1 .+ X .+ 2Y .- Z atol=1e-12
                @test sem.T*(sem.R*u.a) ≈ u.a atol=1e-12
                M = ∫(P ⋅ P; cache=AssemblyCache())
                Mhat = sem.T' * M.A * sem.T
                @test Mhat ≈ Diagonal(expected_mass) atol=1e-12
                @test all(>(0), diag(Mhat))
                K = ∫(Grad(P) ⋅ Grad(P))
                @test sem.T' * K.A * sem.T ≈ expected_stiffness atol=1e-10
                @test M.A ≈ ∫(P ⋅ P; assembly=:ijv).A atol=1e-12
                @test sum(M.A) ≈ 2 - 2*0.08*0.04 + 8*0.08*0.04*0.10/3 atol=1e-12
                L = Field([Material("body")]; type=:ScalarField, dim=3)
                @test ∫(P ⋅ P; gauss=:full).A ≈ ∫(L ⋅ L).A atol=1e-12
            end
        end
    end

    @testset "Linear and quadratic hexahedra" begin
        for order in (1, 2)
            with_test_gmsh() do
                spectral_hex_pair(order)
                P = Field([Material("body")]; type=:ScalarField, dim=3, basis=:spectral)
                sem = spectralTransformation(P; details=true, check=true)
                @test length(intersect(sem.spectral_connectivity...)) == (order+1)^2
                @test sem.R * sem.T ≈ I atol=1e-12
                @test sum(∫(P ⋅ P).A) ≈ 2.0 atol=1e-12
            end
        end
    end

    @testset "Edges, vertices and disconnected elements" begin
        for (shift, disconnected, shared) in (((1, 1, 0), false, 4),
                                               ((1, 1, 1), false, 1),
                                               ((0, 0, 0), true, 0))
            with_test_gmsh() do
                spectral_hex_pair(3; shift, disconnected)
                P = Field([Material("body")]; type=:ScalarField, dim=3, basis=:spectral)
                sem = spectralTransformation(P; details=true, check=true)
                @test length(intersect(sem.spectral_connectivity...)) == shared
                @test sem.spectral_dofs == 2*4^3-shared
                @test sem.R * sem.T ≈ I atol=1e-12
            end
        end
    end

    @testset "Affine 3D diffusion and component ordering" begin
        with_test_gmsh() do
            structured_box_mesh(n=2, order=3)
            material = Material("body")
            P = Field([material]; type=:ScalarField, fieldName=:p, dim=3, basis=:spectral)
            K = ∫(Grad(P) ⋅ Grad(P))
            f = ∫(P ⋅ 2.0; Γ="right")
            @test sum(f.a) ≈ 2.0 atol=1e-12
            support = [BoundaryCondition("left"; field=P, p=1.0)]
            exact = scalarField(P, "body", (x, y, z) -> 1 + 2x)
            @test solveField(K, f; support).a ≈ exact.a atol=1e-11

            U = Field([material]; type=:VectorField, dim=3, basis=:spectral)
            sem = spectralTransformation(U; details=true, check=true)
            X, Y, Z = eachcol(sem.spectral_coordinates)
            v = vectorField(U, "body", [(x,y,z)->x+y, (x,y,z)->2y-z, (x,y,z)->3z])
            @test reshape(sem.R * v.a, 3, :) ≈ [transpose(X+Y); transpose(2Y-Z); transpose(3Z)] atol=1e-12
            @test sem.T * (sem.R * v.a) ≈ v.a atol=1e-12
            C = D(:Solid, material)
            form = SymGrad(U) ⋅ C ⋅ SymGrad(U)
            Ku = ∫(form)
            strain = [1.0, 2.0, 3.0, 1.0, -1.0, 0.0]
            @test dot(v.a, Ku.A*v.a) ≈ dot(strain, C*strain) rtol=1e-11
            L = Field([material]; type=:VectorField, dim=3)
            @test ∫(form; gauss=:full).A ≈ ∫(SymGrad(L) ⋅ C ⋅ SymGrad(L)).A rtol=1e-11
        end
    end

    @testset "Unsupported 3D element families" begin
        with_test_gmsh() do
            tetrahedron = gmsh.model.mesh.getElementType("Tetrahedron", 3)
            incomplete_hex = gmsh.model.mesh.getElementType("Hexahedron", 2, true)
            @test_throws ArgumentError LowLevelFEM._sem_hex_type_data(tetrahedron)
            @test_throws ArgumentError LowLevelFEM._sem_hex_type_data(incomplete_hex)
        end
    end
end
