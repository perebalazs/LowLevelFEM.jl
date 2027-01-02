using Gridap, LinearAlgebra, Statistics, SparseArrays
using Gridap.Geometry: get_grid_topology, get_vertex_coordinates, get_faces, get_face_entity
const model=CartesianDiscreteModel((0.,200.,0.,80.),(4,2))
labels=get_face_labeling(model)
topo=get_grid_topology(model)
coords=get_vertex_coordinates(topo)
function plane_entities(x)
    entities=Set{Int}()
    for d in 0:1
        faces=get_faces(topo,d,0)
        tags=get_face_entity(labels,d)
        for i in eachindex(faces)
            all(j -> abs(coords[j][1]-x)<1e-12, faces[i]) && push!(entities,tags[i])
        end
    end
    collect(entities)
end
using StaticArrays
include("common.jl")
add_tag_from_tags!(labels,"clamp",plane_entities(0.))
add_tag_from_tags!(labels,"load",plane_entities(200.))
const V=TestFESpace(model,ReferenceFE(lagrangian,VectorValue{6,Float64},2);conformity=:H1,dirichlet_tags="clamp")
const U=TrialFESpace(V,zero(VectorValue{6,Float64}))
const dF=Measure(Triangulation(model),5)
const dS=Measure(Triangulation(model),3)
const dB=Measure(BoundaryTriangulation(model;tags="load"),5)
const trc=VectorValue(0.,0.,-2.5,0.,0.,0.)
const loadvec=assemble_vector(v->∫(v⋅trc)*dB,V)
function state(x,g)
 F=B0+SMatrix{3,2}(ntuple(i->g[1+(i-1)÷3,1+(i-1)%3],6))
 L=SMatrix{3,2}(ntuple(i->g[1+(i-1)÷3,4+(i-1)%3],6))
 F,SVector(x[4],x[5],x[6]),L
end
em(x,g)=law(state(x,g)...,Val(false),Val(true))
es(x,g)=law(state(x,g)...,Val(true),Val(true))
energy(x)=∫(em∘(x,∇(x)))*dF+∫(es∘(x,∇(x)))*dS
function potential(z)
 x=FEFunction(U,z)
 assemble_vector(Gridap.gradient(energy,x),V),assemble_matrix(Gridap.hessian(energy,x),U,V)
end
@show pkgversion(Gridap) length(loadvec)
flush(stdout)
function flux(x,g,s)
 P,m,M=law(state(x,g)...,s,Val(false))
 TensorValue{2,6}(Tuple(vec(SMatrix{2,6}(transpose(vcat(P,M))))))
end
function moment(x,g,s)
 _,m,_=law(state(x,g)...,s,Val(false))
 VectorValue(0*m[1],0*m[1],0*m[1],m...)
end
fm(x,g)=flux(x,g,Val(false))
fs(x,g)=flux(x,g,Val(true))
mm(x,g)=moment(x,g,Val(false))
ms(x,g)=moment(x,g,Val(true))
res(x,v)=∫(∇(v)⊙(fm∘(x,∇(x)))+v⋅(mm∘(x,∇(x))))*dF+∫(∇(v)⊙(fs∘(x,∇(x)))+v⋅(ms∘(x,∇(x))))*dS
const op=FEOperator(res,U,V)
weak(z)=Gridap.FESpaces.residual_and_jacobian(op,FEFunction(U,z))
if !("--potential-only" in ARGS)
    xw=bench(weak,loadvec)
    Kw=weak(xw)[2]
    @show norm(Kw-Kw')/norm(Kw)
end
if !("--weak-only" in ARGS)
    xp=bench(potential,loadvec)
    if @isdefined(xw)
        @show norm(xp-xw)/norm(xw)
    end
end
