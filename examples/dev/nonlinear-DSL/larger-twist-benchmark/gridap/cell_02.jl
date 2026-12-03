using Gridap, ForwardDiff, LinearAlgebra, SparseArrays
using Gridap.Geometry: get_grid_topology, get_vertex_coordinates, get_faces, get_face_entity
using Gridap.TensorValues: get_array, HighOrderTensorValue
using Gridap.FESpaces: residual, residual_and_jacobian, residual_and_jacobian!

BLAS.set_num_threads(1)
L, n, order = 10.0, 3, 2
@assert order == 2  # A vizsgált LLFEM-változat Q2/Q1 közelítése.
model = CartesianDiscreteModel((0.0,L,0.0,1.0,0.0,1.0),(10n,n,n))
labels = get_face_labeling(model)
topology = get_grid_topology(model)
vertices = get_vertex_coordinates(topology)
for (name,value) in (("left",0.0),("right",L))
    entities = Int[]
    for dim in 0:2
        faces, tags = get_faces(topology,dim,0), get_face_entity(labels,dim)
        for i in eachindex(faces)
            all(j -> abs(vertices[j][1]-value)<1e-12,faces[i]) && push!(entities,tags[i])
        end
    end
    add_tag_from_tags!(labels,name,unique(entities))
end

V = TestFESpace(model,ReferenceFE(lagrangian,VectorValue{3,Float64},order);
                conformity=:H1,dirichlet_tags="left")
Q = TestFESpace(model,ReferenceFE(lagrangian,Float64,order-1);conformity=:H1)
U, Pspace = TrialFESpace(V,VectorValue(0.0,0.0,0.0)), TrialFESpace(Q)
X, Y = MultiFieldFESpace([U,Pspace]), MultiFieldFESpace([V,Q])
Ω = Triangulation(model)
Γ = BoundaryTriangulation(model;tags="right")
dΩ, dΓ = Measure(Ω,2order+1), Measure(Γ,2order+1)
E, ν = 200.0, 0.49
μ, κ = E/(2*(1+ν)), E/(3*(1-2ν))
(; cells=num_cells(Ω), free_dofs=num_free_dofs(X),
   Julia=VERSION, Gridap=Base.pkgversion(Gridap),
   Julia_threads=Threads.nthreads(), BLAS_threads=BLAS.get_num_threads())
