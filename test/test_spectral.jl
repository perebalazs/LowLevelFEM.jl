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
        c = nodesToElements(scalarField(P, "body", (x, y, z) -> 1 + x))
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
