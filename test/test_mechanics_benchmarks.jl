using ForwardDiff

@testset "Cantilever rod axial frequencies" begin
    with_test_gmsh() do
        L, E, ρ, A = 2.0, 120.0, 3.0, 0.4
        line_mesh(; lx=L, n=12, order=2)
        U = Field([Material("body"; E, ρ)]; type=:ScalarField, dim=1, fieldName=:u)
        K = ∫(Grad(U) ⋅ (E*A) ⋅ Grad(U); threads=1)
        M = ∫(U ⋅ (ρ*A) ⋅ U; threads=1)
        support = [BoundaryCondition("left"; field=U, u=0.0)]
        λ, _ = solveEigen(Symmetric(K), Symmetric(M); support, n=3, solver=:direct, output=:raw)
        ω = ((2 .* (1:3) .- 1) .* π/(2L)) .* sqrt(E/ρ)
        @test maximum(abs.(sqrt.(λ)./ω .- 1)) < 5e-4
    end
end

@testset "Slender cantilever bending frequencies" begin
    with_test_gmsh() do
        L, h, E, ρ = 2.0, 0.05, 120.0, 3.0
        structured_rect_mesh(; lx=L, ly=h, nx=16, ny=2, order=2)
        mat = Material("body"; E, ν=0.3, ρ)
        U = Field([mat]; type=:VectorField, dim=2, fieldName=:u)
        B = SymGrad(U)
        K = ∫(B ⋅ D(:PlaneStress,mat) ⋅ B; threads=1)
        M = ∫(U ⋅ ρ ⋅ U; threads=1)
        support = [BoundaryCondition("left"; field=U, ux=0.0, uy=0.0)]
        λ, _ = solveEigen(Symmetric(K), Symmetric(M); support, n=3, solver=:direct, output=:raw)
        # Roots of cos(β)cosh(β) = -1 for a clamped-free Euler–Bernoulli beam.
        β = [1.875104068712, 4.694091132974, 7.854757438238]
        ω = β.^2/L^2 .* sqrt(E*h^2/(12ρ))
        @test maximum(abs.(sqrt.(λ)./ω .- 1)) < 0.015
    end
end

@testset "Homogeneous finite Neo-Hookean deformation" begin
    with_test_gmsh() do
        structured_box_mesh(n=2,order=1)
        mat = Material("body"; E=120.0, ν=0.3)
        U = Field([mat]; type=:VectorField, dim=3, fieldName=:u)
        G = Grad(U)
        μ, λ = mat.μ, mat.λ
        energy = Potential() do g
            Fq = I + transpose(reshape(g,3,3))
            logJ = log(det(Fq))
            return μ/2*(sum(abs2,Fq)-3) - μ*logJ + λ/2*logJ^2
        end

        affine(H) = vectorField(U,"body",[(x,y,z) -> dot(H[i,:],(x,y,z)) for i in 1:3])
        function face_load(P)
            return ∫(U ⋅ (-P[:,1]); Γ="left", threads=1) +
                   ∫(U ⋅ P[:,1]; Γ="right", threads=1) +
                   ∫(U ⋅ (-P[:,2]); Γ="bottom", threads=1) +
                   ∫(U ⋅ P[:,2]; Γ="top", threads=1) +
                   ∫(U ⋅ (-P[:,3]); Γ="rear", threads=1) +
                   ∫(U ⋅ P[:,3]; Γ="front", threads=1)
        end

        F = [1.18 0.12 -0.02; -0.04 0.94 0.03; 0.02 0.05 1.08]
        H = [0.07 -0.03 0.02; 0.04 -0.05 0.01; 0.03 0.01 0.06]
        u, v = affine(F-I), affine(H)
        r, K = ∫(energy(G(u)); Ω="body", threads=1)
        FinvT = inv(F)'
        γ = λ*log(det(F))-μ
        # P = μF + γF⁻ᵀ and its directional derivative at the prescribed F.
        P = μ*F + γ*FinvT
        dP = μ*H + λ*tr(F\H)*FinvT - γ*FinvT*H'*FinvT
        @test r.a ≈ face_load(P).a rtol=1e-10
        @test (K*v).a ≈ face_load(dP).a rtol=1e-10
    end
end
