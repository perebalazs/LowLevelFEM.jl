using ForwardDiff

# Plane strain. Eliminating p gives the compressible Neo-Hookean density.
function _nh_energies(U, Q, cache)
    μ, κ = 2.0, 20.0
    G = Grad(U)
    J(g) = (1+g[1])*(1+g[4]) - g[2]*g[3]
    iso(g) = μ/2*(sum(abs2,g) + 2*(g[1]+g[4])) - μ*log(J(g))
    ψ = Potential(g -> iso(g) + κ/2*log(J(g))^2)
    mixed = Potential((g,p) -> iso(g) + p*log(J(g)) - p^2/(2κ))
    force = Potential(v -> v[1])
    W = ∫(force(U); Γ="right", cache)
    A = ∫(ψ(G); Ω="body", cache)
    B = ∫(mixed(G,Q); Ω="body", cache)
    return (; ψ, mixed, W, A, B)
end

@testset "Hyperelastic variations ($basis)" for basis in (:lagrange,:spectral)
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=2)
        mat = Material("body")
        U = Field([mat]; type=:VectorField, fieldName=:u, dim=2, basis)
        Q = Field([mat]; type=:ScalarField, fieldName=:p, dim=2, reducedOrder=true, basis)
        G = Grad(U)
        cache = AssemblyCache()
        (; ψ, mixed, W, A, B) = _nh_energies(U, Q, cache)
        u = vectorField(U,"body",[(x,y,z)->0.12x+0.03y^2,(x,y,z)->0.02x-0.01x*y,0.0])
        v = vectorField(U,"body",[(x,y,z)->x+0.3y,(x,y,z)->x*y,0.0])
        p = scalarField(Q,"body",(x,y,z)->2.1+x-y)
        q = scalarField(Q,"body",(x,y,z)->0.1+x+y)
        f = ∫(U ⋅ [1.,0.]; Γ="right")
        h = 1e-6
        E, r, K = variations(A, u)
        r0, K0 = ∫(ψ(G(u)); Ω="body", threads=1)
        @test r.a ≈ r0.a
        @test K.A ≈ K0.A
        @test (A(u+h*v)-A(u-h*v))/(2h) ≈ dot(r.a,v.a) rtol=1e-7
        @test (δ(A)(u+h*v).a-δ(A)(u-h*v).a)/(2h) ≈ (K*v).a rtol=1e-7

        Π = B - W
        E, r, K = variations(Π,u,p)
        r0,K0 = ∫(mixed(G(u),Q(p)); Ω="body", threads=1)
        @test E ≈ Π(u,p)
        @test E ≈ B(u,p) - dot(u.a,f.a)
        @test r.problems == K.problems == [U,Q]
        @test r.a ≈ r0.a - vcat(f.a,zeros(size(p.a)))
        @test K.A ≈ K0.A
        @test K.A ≈ K.A'
        @test norm(K.A[1:ndofs(U),ndofs(U)+1:end]) > 0
        @test δ(Π)(u,p).a ≈ r.a
        @test δ2(Π)(u,p).A ≈ K.A
        rr, KK = δ_δ2(Π)(u,p)
        @test rr.a ≈ r.a
        @test KK.A ≈ K.A
        d = vcat(v.a,q.a)
        @test (Π(u+h*v,p+h*q)-Π(u-h*v,p-h*q))/(2h) ≈ dot(r.a,d) rtol=1e-7
        @test (δ(Π)(u+h*v,p+h*q).a-δ(Π)(u-h*v,p-h*q).a)/(2h) ≈ K.A*d rtol=1e-7
        @test_throws ArgumentError Π(p,u)
        @test_throws ArgumentError Π(u)

        # First use of Q precedes the coupled term, reversing its local order.
        C = ∫(Potential(s -> s^2/2)(Q); gauss=:full, cache)
        M = ∫(Q ⋅ Q; gauss=:full)
        D = C + Π
        rr, KK = δ_δ2(D)(p,u)
        idx = vcat(ndofs(U)+1:ndofs(U)+ndofs(Q), 1:ndofs(U))
        @test rr.problems == KK.problems == [Q,U]
        @test rr.a ≈ r.a[idx,:] + vcat(M.A*p.a,zeros(size(u.a)))
        @test KK.A ≈ K.A[idx,idx] + blockdiag(M.A,spzeros(ndofs(U),ndofs(U)))
        @test δ2(C + A)(p,u).A ≈ blockdiag(M.A,δ2(A)(u).A)
    end
end

@testset "Stationary Neo-Hookean bar ($basis)" for basis in (:lagrange,:spectral)
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=2)
        mat = Material("body")
        U = Field([mat]; type=:VectorField, fieldName=:u, dim=2, basis)
        Q = Field([mat]; type=:ScalarField, fieldName=:p, dim=2, reducedOrder=true, basis)
        (; W, A, B) = _nh_energies(U, Q, AssemblyCache())
        u0 = vectorField(U,"body",[0.,0.,0.])
        p0 = scalarField(Q,"body",0.)
        support = [BoundaryCondition("left"; field=U, ux=0.0),
                   BoundaryCondition("bottom"; field=U, uy=0.0),
                   BoundaryCondition("top"; field=U, uy=0.0)]
        a = 1.2
        traction = 2*(a - inv(a)) + 20*log(a)/a
        exact = vectorField(U,"body",[(x,y,z)->(a-1)*x,0.0,0.0])
        u = solveField(A - traction*W; support, initial=u0, nonlinear=true)
        @test u.a ≈ exact.a rtol=1e-8
        @test norm(δ(A-traction*W)(u).a) > 1 # constraint reactions
        info = solveField(B; support, initial=(u0,p0), nonlinear=true, work=traction*W,
                          steps=3, adaptive=false, return_info=true, rtol=1e-10)
        v, p = info.solution
        @test v.a ≈ exact.a rtol=1e-9
        @test all(isapprox.(p.a, 20*log(a); rtol=1e-9))
        @test B(v,p) ≈ A(v)
        @test [h.load for h in info.history] ≈ [1/3,2/3,1.]
        @test all(h -> h.status == :converged && h.residual <= h.tolerance, info.history)
        path = solveField(B; support, nonlinear=true, work=traction*W, steps=3,
                          adaptive=false, save_every=1, return_info=true, rtol=1e-10)
        vs, ps = path.solution
        @test vs.model === U && ps.model === Q
        @test vs.nsteps == ps.nsteps == 3
        @test vs.t == ps.t == [h.load for h in path.history]
        @test vs.a[:,end] ≈ vec(v.a)
        @test ps.a[:,end] ≈ vec(p.a)
        # Read both Gmsh views back, including intermediate displacements and pressures.
        uv = showDoFResults(vs, :uvec; factor=1.0)
        pv = showDoFResults(ps, :p)
        for j in 1:vs.nsteps
            _, nodes, values, t, nc = gmsh.view.getModelData(uv, j-1)
            @test t == vs.t[j] && nc == 3
            @test first.(values) ≈ vs.a[2 .* nodes .- 1, j]
            stretch = 1 + maximum(first.(values))
            @test 2*(stretch - inv(stretch)) + 20*log(stretch)/stretch ≈ t*traction
            _, _, pressures, tp, np = gmsh.view.getModelData(pv, j-1)
            @test tp == t && np == 1
            @test all(isapprox.(first.(pressures), 20*log(stretch)))
        end
        @test iszero(norm(u0.a)) && iszero(norm(p0.a))
        @test_throws ArgumentError solveField(B; support, initial=(p0,u0), nonlinear=true)
        # One linear solve and the nonlinear solver agree in the quadratic limit.
        G = Grad(U)
        C = ∫(Potential((g,s)->sum(abs2,g)/2 + s*(g[1]+g[4]) - s^2/2)(G,Q)) - W
        ul, pl = solveField(C; support)
        un, pn = solveField(C; support, nonlinear=true)
        @test un.a ≈ ul.a
        @test pn.a ≈ pl.a
    end
end
