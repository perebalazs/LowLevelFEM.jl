using ForwardDiff
import Tensors

@testset "GLL field sampling and pointwise algebra" begin
    with_test_gmsh() do
        line_mesh(n=2, order=3)
        P = Field([Material("body")]; type=:ScalarField, dim=1, basis=:spectral)
        x = ScalarField(P, "body", (x,y,z)->x)
        u = scalarField(P, "body", (x,y,z)->x^3)
        a = nodesToElements(u)
        @test a.sampling === :gll
        @test a.A ≈ (x^3).A
        @test elementsToNodes(a).a ≈ u.a
        @test nodesToElements(nodesToElements(a; sampling=:lagrange); sampling=:gll).A ≈ a.A
        @test nodesToElements(a) === a
        @test_throws ArgumentError a + nodesToElements(u; sampling=:lagrange)
        @test (a + u).A ≈ (2a).A
        @test_throws ArgumentError a * nodesToElements(u; sampling=:lagrange)

        # A nonlinear intermediate has degree six, above the mesh order.
        # A Gmsh-node interpolation between these operations changes the result.
        sq = a*a
        @test sq.sampling === :gll
        @test (sqrt(sq) + a - 2a).A ≈ zero(a).A atol=1e-14
        @test mapScalarField((a,b,c)->a*b+c, a, x, a).A ≈ (a*x + a).A
        @test ∂x(a).A ≈ (3*x^2).A atol=1e-12
        @test ∂x(u).sampling === :gll
        @test ∂x(u).A ≈ ∂x(a).A
        @test ∂y(a).A ≈ zero(a).A atol=1e-12
        @test LowLevelFEM.∂e(a, 1).A ≈ ∂x(a).A

        timed = ScalarField(P, "body", (x,y,z,t)->t*x; steps=3)
        @test ∂t(timed).sampling === :gll
        @test ∂t(timed).A ≈ ScalarField(x; steps=3).A
        @test integrate(timed).sampling === :gll
        @test integrate(P, "body", sq) ≈ sum(∫(P ⋅ sq).a) atol=1e-12
        @test_throws ArgumentError integrate(P, "body", sq; order=8)
        @test integrate(t -> t*sq, 0.0, 1.0).A ≈ (sq/2).A
        @test mergeFields([a,a]).sampling === :gll

        V = VectorField([a, 2.0, x])
        T = TensorField([a 0 0; 0 2.0 0; 0 0 x])
        @test V.sampling === T.sampling === :gll
        @test V[1].A ≈ a.A
        @test T[3,3].A ≈ x.A
        @test probe(a, 0.17, 0.0, 0.0) ≈ 0.17^3
        @test probe(V, 0.17, 0.0, 0.0) ≈ [0.17^3,2.0,0.17]
        @test probe(T, 0.17, 0.0, 0.0) ≈ Diagonal([0.17^3,2.0,0.17])
        @test TensorField(P, "body", fill(2.0,3,3)).sampling === :gll
        @test VectorField(P, "body", (x,y,z)->(x^3,2.0,x)).A ≈ V.A
        @test (a*V)[3].A ≈ (a*x).A
        @test dot(V,V).A ≈ (sq + 4 + x^2).A
        @test (V ∘ V)[1,3].A ≈ (a*x).A
        @test (T*T')[1,1].A ≈ sq.A
        @test det(T).A ≈ (2a*x).A
        @test trace(T).A ≈ (a+x+2).A
        @test ∇(V)[1,1].A ≈ ∂x(a).A atol=1e-12
        @test ∇(T; nabla=:div)[1].A ≈ ∂x(a).A atol=1e-12
        @test (V × VectorField([0,0,x]))[2].A ≈ (-a*x).A
        @test projectTo2D(V).sampling === :gll
        @test expandTo3D(projectTo2D(V))[2].A ≈ V[2].A

        trial = copy(T)
        trial[1,1] = a + 1
        @test trial[1,1].A ≈ (a+1).A
        @test T[1,1].A ≈ a.A
        @test_throws ArgumentError (trial[1,1] = nodesToElements(a; sampling=:lagrange))

        mktempdir() do dir
            for f in (a,V,T)
                path = joinpath(dir, string(typeof(f)))
                saveField(path, f)
                restored = loadField(path)
                @test restored isa typeof(f)
                @test restored.sampling === :gll
                @test restored.A == f.A
                @test restored.numElem == f.numElem
            end
        end
        view = showElementResults(a)
        kind, tags, values, _, nc = gmsh.view.getModelData(view, 0)
        @test kind == "ElementNodeData"
        @test nc == 1
        expected = Dict(zip(a.numElem, nodesToElements(a; sampling=:lagrange).A))
        @test values ≈ [vec(expected[tag]) for tag in tags]
        @test a.sampling === :gll
        view = showHeatFluxResults(V, :q; smooth=false)
        _, tags, values, _, nc = gmsh.view.getModelData(view, 0)
        @test nc == 1
        magnitude = nodesToElements(norm(V); sampling=:lagrange)
        @test values ≈ [vec(magnitude.A[findfirst(==(tag),magnitude.numElem)]) for tag in tags]
    end
end

@testset "GLL constitutive tensor and tangent fields" begin
    with_test_gmsh() do
        structured_box_mesh(n=1, order=3)
        U = Field([Material("body")]; type=:VectorField, dim=3, basis=:spectral)
        C = TensorField(U, "body", [1.2 0 0; 0 1.0 0; 0 0 1.0])
        k = ScalarField(U, "body", (x,y,z)->1+x^4)
        energy(C,p) = p.k*(C[1,1]-1)^2/8
        response = energyMaterial(energy, C; params=(; k))
        @test response.S.sampling === :gll
        @test all(D -> D.sampling === :gll, response.D)
        @test response.S[1,1].A ≈ (0.1k).A
        @test response.D[1,1].A ≈ k.A
        B = SymGrad(U)
        @test ∫(B ⋅ response.D ⋅ B).A ≈ ∫(B ⋅ Diagonal([1.0,0,0,0,0,0]) ⋅ B; weight=k).A
    end
end

@testset "GLL coefficients and oriented traces" begin
    for dim in (2,3)
        with_test_gmsh() do
            if dim == 2
                structured_rect_mesh(n=2, order=3)
            else
                structured_box_mesh(n=1, order=3)
            end
            P = Field([Material("body")]; type=:ScalarField, dim, basis=:spectral)
            evaluate(x,y,z) = 1 + x + y^4 + z^4
            volume = ScalarField(P, "body", evaluate)
            analytic = ScalarField(P, "right", evaluate)
            trace_field = elementsToElements(volume; onPhysicalGroup="right")
            @test trace_field.sampling === :gll
            reference = Dict(zip(analytic.numElem, analytic.A))
            @test trace_field.A ≈ [reference[e] for e in trace_field.numElem] atol=1e-12

            F = ∫(P ⋅ trace_field; Γ="right")
            @test F.a ≈ ∫(P ⋅ analytic; Γ="right").a
            @test sum(F.a) ≈ 2 + (dim-1)/5 atol=1e-12
            @test ∇(volume).sampling === :gll

            q = volume^2
            cache = AssemblyCache()
            K = ∫(P ⋅ q ⋅ P; cache)
            @test K.A ≈ ∫(P ⋅ P; weight=q, assembly=:ijv).A atol=1e-12
            @test K.A ≈ ∫(P ⋅ [1.0;;] ⋅ reshape([q],1,1) ⋅ P; cache).A atol=1e-12
            sem = spectralTransformation(P; details=true)
            M = ∫(P ⋅ P)
            Mhat = sem.T' * M.A * sem.T
            x, y, z = eachcol(sem.spectral_coordinates)
            values = evaluate.(x,y,z).^2
            @test sem.T' * K.A * sem.T ≈ Diagonal(diag(Mhat) .* values) atol=1e-12
            onefield = scalarField(P, "body", 1.0)
            @test (K*onefield).a ≈ ∫(P ⋅ q).a atol=1e-12
            law = Nonlinear((s,c)->s*c)
            pot = Potential((s,c)->c*s^2/2)
            for expr in (P ⋅ law(P(onefield),q), pot(P(onefield),q))
                r, Kp = ∫(expr; cache)
                @test Kp.A ≈ K.A atol=1e-12
                @test r.a ≈ (K*onefield).a atol=1e-12
            end
            @test_throws ArgumentError ∫(P ⋅ q ⋅ P; gauss=:full, threads=1)
            @test_throws ArgumentError ∫(P ⋅ q; gauss=:full, threads=1)
        end
    end
end

@testset "GLL plastic state under loading, unloading and reloading" begin
    with_test_gmsh() do
        line_mesh(n=2, order=3)
        P = Field([Material("body")]; type=:ScalarField, dim=1, basis=:spectral)
        E, H, σy = 100.0, 20.0, 5.0
        initial = (plastic=ScalarField(P, "body", 0.0), hardening=ScalarField(P, "body", 0.0))
        function return_map(u, previous)
            ε = ∂x(u)
            σtrial = E*(ε-previous.plastic)
            Δγ = mapScalarField(x -> max(x,0), abs(σtrial)-σy-H*previous.hardening)/(E+H)
            plastic = previous.plastic + Δγ*mapScalarField(sign, σtrial)
            hardening = previous.hardening + Δγ
            σ = E*(ε-plastic)
            Ct = mapScalarField(dγ -> dγ > 0 ? E*H/(E+H) : E, Δγ)
            return (; plastic, hardening, σ, Ct)
        end
        u(load) = scalarField(P, "body", (x,y,z)->load*x^2/2)
        ξ = ScalarField(P,"body",(x,y,z)->x)
        expected(load) = mapScalarField(x->max(E*load*x-σy,0)/(E+H), ξ)
        loaded = return_map(u(0.25), initial)
        @test loaded.plastic.A ≈ expected(0.25).A atol=1e-13
        @test loaded.hardening.A ≈ loaded.plastic.A
        @test initial.plastic.A ≈ zero(initial.plastic).A
        @test all(f->f.sampling === :gll, loaded)
        before_trial = copy(loaded.plastic)
        unloaded = return_map(u(0.19), loaded)
        @test unloaded.hardening.A ≈ loaded.hardening.A atol=1e-13
        @test unloaded.Ct.A ≈ ScalarField(P,"body",E).A
        reloaded = return_map(u(0.32), unloaded)
        @test reloaded.plastic.A ≈ expected(0.32).A atol=1e-13
        @test loaded.plastic.A == before_trial.A
        G = Grad(P)
        K = ∫(G ⋅ loaded.Ct ⋅ G)
        p = u(0.25)
        δ = u(1e-6)
        rplus = ∫(G ⋅ return_map(p+δ, initial).σ)
        rminus = ∫(G ⋅ return_map(p-δ, initial).σ)
        @test (rplus.a-rminus.a)/2 ≈ (K*δ).a rtol=1e-7
    end
end
