@testset "Field algebra" begin
    P = Problem([material("dummy")], type=:dummy)

    t = [0.0]

    A = ScalarField(
        [reshape([1.0, 2.0, 3.0], 3, 1)],
        [;;],
        t,
        [1],
        1,
        :scalar,
        P
    )

    B = ScalarField(
        [reshape([2.0, 4.0, 6.0], 3, 1)],
        [;;],
        t,
        [1],
        1,
        :scalar,
        P
    )

    @test isElementwise(A)
    @test isElementwise(B)

    @test (A + B).A[1][:,1] ≈ [3.0, 6.0, 9.0]
    @test (B - A).A[1][:,1] ≈ [1.0, 2.0, 3.0]
    @test (A * B).A[1][:,1] ≈ [2.0, 8.0, 18.0]
    @test (B / A).A[1][:,1] ≈ [2.0, 2.0, 2.0]
    @test (2.0 * A).A[1][:,1] ≈ [2.0, 4.0, 6.0]
    @test (A + 1.0).A[1][:,1] ≈ [2.0, 3.0, 4.0]
end

@testset "Field constructors, conversion and restricted support" begin
    with_test_gmsh() do
        structured_box_mesh(n=1, order=1)
        P = Field([Material("body")], type=:ScalarField, dim=3, fieldName=:p)
        f(x, y, z) = 1.0 + x + 2y + 3z
        nodal = scalarField(P, "body", f)
        elementwise = ScalarField(P, "body", f)
        @test isNodal(nodal)
        @test isElementwise(elementwise)
        @test elementsToNodes(elementwise).a ≈ nodal.a atol=1e-12
        converted = nodesToElements(nodal)
        @test converted.numElem == elementwise.numElem
        @test converted.A ≈ elementwise.A
        @test elementsToNodes(converted).a ≈ nodal.a atol=1e-12

        for (field, components) in ((ScalarField(P, "body", 2.0), 2.0),
                                    (VectorField(P, "body", [1.0, 2.0, 3.0]), [1.0, 2.0, 3.0]),
                                    (TensorField(P, "body", Matrix{Float64}(I, 3, 3)), Matrix{Float64}(I, 3, 3)))
            restricted = elementsToElements(field; onPhysicalGroup="right", fromPhysicalGroup="body")
            @test !isempty(restricted.numElem)
            @test restricted.numElem != field.numElem
            test_constant_field(restricted, components)
            test_constant_field(nodesToElements(elementsToNodes(field)), components)
        end
    end
end

@testset "Voigt vectors and full tensors" begin
    M = [1 4 6; 4 2 5; 6 5 3]
    @test vectorToTensor(1:6) == M
    @test vectorToTensor(reshape(1:6, 6, 1)) == M
    @test vectorToTensor([1,2,3,8,10,12]; engineering=true) == M
    @test vectorToTensor(1:9) == [1 4 7; 2 5 8; 3 6 9]
    @test_throws DimensionMismatch vectorToTensor(zeros(2, 3))
    @test_throws DimensionMismatch vectorToTensor(zeros(5))
    @test_throws ArgumentError vectorToTensor(1:9; engineering=true)

    with_test_gmsh() do
        structured_box_mesh(n=1, order=2)
        mat = Material("body")
        for basis in (:lagrange, :spectral)
            U = Field([mat]; type=:VectorField, dim=3, fieldName=:u, basis)
            T = TensorField(U, "body", Float64.(M))
            v = tensorToVector(T)
            B = vectorToTensor(reshape(v, 6, 1))
            @test B.A == T.A
            @test B.sampling == T.sampling
            @test B.numElem == T.numElem
            @test B.model === U
            e = tensorToVector(T; engineering=true)
            @test vectorToTensor(e; engineering=true).A == T.A
            @test vectorToTensor(v).A == T.A
            σ = vectorToTensor(ConstitutiveMatrix(:Solid, mat) * e)
            test_constant_field(σ, mat.λ * tr(M) * I + 2mat.μ * M)
            full = TensorField(U, "body", reshape(collect(1.0:9.0), 3, 3))
            @test vectorToTensor(vec(tensorToMatrix(full))).A == full.A
            N = mergeFields([elementsToNodes(T), elementsToNodes(2T)])
            C = vectorToTensor(tensorToVector(N; engineering=true); engineering=true)
            @test isNodal(C) && C.t == N.t && C.nsteps == 2
            @test C.a == N.a
        end
    end
end

@testset "Field representation and eigen metadata lifecycle" begin
    with_test_gmsh() do
        structured_rect_mesh(n=1)
        mat = Material("body")
        P = Problem([mat], type=:VectorField, dim=2, fieldName=:u)
        Ps = Problem([mat], type=:ScalarField, dim=2, fieldName=:s)
        Pt = Problem([mat], type=:TensorField, dim=2, fieldName=:T)

        t = [2.0, 5.0]
        nv, ns, nt = ndofs(P), ndofs(Ps), ndofs(Pt)

        u = VectorField(Matrix{Float64}[], ones(nv, 2), copy(t), Int[],
                        2, :v2D, P, :eigen_real)
        s = ScalarField(Matrix{Float64}[], ones(ns, 2), copy(t), Int[],
                        2, :scalar, Ps, :eigen_imag)
        T = TensorField(Matrix{Float64}[], ones(nt, 2), copy(t), Int[],
                        2, :tensor, Pt, :eigen_real)

        # A representation-only conversion retains eigenvalue metadata.
        ue = nodesToElements(u)
        @test ue.kind === :eigen_real
        @test elementsToNodes(ue).kind === :eigen_real
        @test ue.t == t

        # copy must be independent, including element data matrices.
        uc = copy(u)
        @test uc.kind === :eigen_real
        @test uc.t == u.t
        uc.a[1, 1] = 99.0
        @test u.a[1, 1] == 1.0
        uec = copy(ue)
        uec.A[1][1, 1] = 99.0
        @test ue.A[1][1, 1] == 1.0

        # Uniform real scalar scaling preserves the eigenvector identity.
        for f in (u, s, T)
            @test (2.0 * f).kind === f.kind
            @test (f * 2.0).kind === f.kind
            @test (f / 2.0).kind === f.kind
            @test (f * 2.0).t == t
        end
        @test (-u).kind === :eigen_real

        # The result of a general field operation is an ordinary field.
        @test (u + u).kind === :field
        @test (u - u).kind === :field
        @test (s + s).kind === :field
        @test (T + T).kind === :field
        @test u[1].kind === :field
        @test (3.0 / s).kind === :field

        # Concatenation as a time history must not shift eigenvalues.

        # JLD2 persistence preserves kind and eigenvalue labels.
        mktempdir() do tmp
            for (i, f) in enumerate((u, s, T))
                path = joinpath(tmp, "kind_$(i)")
                saveField(path, f)
                loaded = loadField(path)
                @test typeof(loaded) === typeof(f)
                @test loaded.kind === f.kind
                @test loaded.t == f.t
                @test loaded.a == f.a
            end
        end
    end
end

@testset "Nodal vector and tensor components" begin
    with_test_gmsh() do
        structured_rect_mesh(n=2, order=2)
        mat = Material("body")
        U = Field([mat], type=:VectorField, dim=2, fieldName=:u)
        x = scalarField(U, "body", (x,y,z)->x)
        y = ScalarField(U, "body", (x,y,z)->y)
        yn = elementsToNodes(y)
        f(x,y,z) = y

        u = vectorField(U, "body", [0, 0])
        @test isNodal(u) && u.type === :v2D && size(u.a) == (ndofs(U), 1)
        @test u.a == vectorField(U, "body", [0, 0, 7]).a
        @test iszero(u.a)
        for v in (vectorField(U, "body", [x, f]), vectorField(U, "body", [x, y]),
                  vectorField([x, yn]), vectorField([x, y]))
            @test v.type === :v2D && v.model === U
            @test v.a[1:2:end, :] ≈ x.a
            @test v.a[2:2:end, :] ≈ yn.a
        end
        @test vectorField([y, 0]).a ≈ vectorField(U, "body", [y, 0]).a
        @test vectorField([x, 0, 0]).type === :v3D
        @test vectorField([x, yn, x]).a ≈ elementsToNodes(VectorField([x, yn, x])).a

        # The group also restricts supplied fields, including on boundary nodes.
        mask = scalarField(U, "right", 1).a
        right = vectorField(U, "right", [y, 2])
        @test right.a[1:2:end, :] ≈ yn.a .* mask
        @test right.a[2:2:end, :] ≈ 2mask
        v = vectorField(U, [field("body", fx=x, fy=3), field("right", fy=y)])
        @test v.a[1:2:end, :] ≈ x.a
        @test v.a[2:2:end, :] ≈ 3 .* (1 .- mask) .+ yn.a .* mask

        test_constant_field(tensorField(U, "body", [1 2; 3 4]), [1 2 0; 3 4 0; 0 0 0])
        A = tensorField(U, "body", [x 2; f 4])
        @test A.type === :e && isNodal(A)
        @test A.a[1:9:end, :] ≈ x.a
        @test A.a[2:9:end, :] ≈ yn.a
        @test all(==(2), A.a[4:9:end, :])
        @test tensorField([x 2; yn 4]).a ≈ A.a
        @test tensorField([x 2; y 4]).a ≈ A.a
        @test tensorField(U, "right", [x 2; y 4]).a ≈ A.a .* repeat(mask, inner=(9,1))
        @test tensorField(U, "body", [x 2 0; y 4 0; 0 0 0]; type=:tensor).type === :tensor

        history = mergeFields([x, 2x])
        for v in (vectorField([history, 1]), vectorField(U, "body", [history, 1]))
            @test v.nsteps == 2 && v.t == history.t
            @test v.a[1:2:end, :] == history.a
            @test all(isone, v.a[2:2:end, :])
        end
        H = tensorField(U, "body", [history f; 0 1])
        @test H.t == history.t && H.a[1:9:end, :] == history.a
        @test H.a[4:9:end, :] ≈ repeat(yn.a, 1, 2)
        @test tensorField([history 0; 0 1]).a ≈ tensorField([nodesToElements(history) 0; 0 1]).a

        other = Field([mat], type=:ScalarField, dim=2, fieldName=:s)
        s = scalarField(other, "body", 1)
        @test_throws ArgumentError vectorField([x, s])
        @test_throws ArgumentError tensorField(U, "body", [s 0; 0 1])
        @test_throws ArgumentError vectorField(U, "body", [x, history])
        @test_throws ArgumentError tensorField([x 0; 0 history])
        @test_throws ArgumentError vectorField([1, 2])
        @test_throws ArgumentError tensorField([1 2; 3 4])
        @test_throws DimensionMismatch vectorField(U, "body", [1])
        @test_throws DimensionMismatch tensorField(zeros(2, 3))
    end

    with_test_gmsh() do
        structured_box_mesh(n=1, order=3)
        U = Field([Material("body")], type=:VectorField, dim=3, fieldName=:u, basis=:spectral)
        z = ScalarField(U, "body", (x,y,z)->z)
        zn = elementsToNodes(z)
        @test vectorField(U, "body", [1, z, 3]).a ≈ vectorField([1, zn, 3]).a
        @test vectorField([1, z, 3]).a ≈ vectorField([1, zn, 3]).a
        M = [1 2 3; 4 z 6; 7 8 9]
        @test tensorField(U, "body", M).a ≈ tensorField(M).a
        @test tensorField(M).a ≈ tensorField([1 2 3; 4 zn 6; 7 8 9]).a
        @test_throws DimensionMismatch vectorField(U, "body", [0, 0])
        @test_throws DimensionMismatch tensorField(U, "body", zeros(2, 2))
    end
end
