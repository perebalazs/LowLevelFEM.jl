using Gridap, LinearAlgebra, Statistics, SparseArrays
using Gridap.Geometry: get_grid_topology, get_vertex_coordinates, get_faces, get_face_entity
using Gridap.FESpaces: num_free_dofs, FEFunction, residual_and_jacobian, residual_and_jacobian!, residual
BLAS.set_num_threads(1)

# The reference geometry is affine, so the Q1 geometry of this Cartesian
# model is identical to the straight Q2 geometry of the LLFEM mesh.
const model=CartesianDiscreteModel((0.,4.,-0.5,0.5,-0.5,0.5),(12,3,3))
labels=get_face_labeling(model)
topo=get_grid_topology(model)
coords=get_vertex_coordinates(topo)
function plane_entities(x)
    entities=Set{Int}()
    for d in 0:2
        faces=get_faces(topo,d,0)
        tags=get_face_entity(labels,d)
        for i in eachindex(faces)
            all(j -> abs(coords[j][1]-x)<1e-12, faces[i]) && push!(entities,tags[i])
        end
    end
    collect(entities)
end
add_tag_from_tags!(labels,"clamp",plane_entities(0.0))
add_tag_from_tags!(labels,"loaded",plane_entities(4.0))
const V=TestFESpace(model,ReferenceFE(lagrangian,VectorValue{3,Float64},2);
    conformity=:H1,dirichlet_tags="clamp")
const Q=TestFESpace(model,ReferenceFE(lagrangian,Float64,1);conformity=:H1)
const U=TrialFESpace(V,VectorValue(0.,0.,0.))
const Pspace=TrialFESpace(Q)
const X=MultiFieldFESpace([U,Pspace])
const Y=MultiFieldFESpace([V,Q])
const Ω=Triangulation(model)
const Γ=BoundaryTriangulation(model;tags="loaded")
const dΓ=Measure(Γ,5)
const traction=VectorValue(0.,0.,-0.02)
const μ,ν=1.,0.495
const κ=2μ*(1+ν)/(3*(1-2ν))
const μ1,μ2=0.6μ,0.4μ
const λ=Ref(1.0)

# Gridap stores its displacement gradient in the transposed convention.
# Use A = I + grad(u); the isotropic energy invariants are unchanged by
# transpose, so the conjugate stress is expressed in this convention.
function stress(H,p)
    A=one(H)+H
    j=det(A)
    C=transpose(A)⋅A
    N=transpose(inv(A))
    a=j^(-2/3)
    μ1*a*(A-tr(C)/3*N) + μ2/2*a^2*(A⋅C-(C⊙C)/3*N) + p*j*N
end
jacdet(H)=det(one(H)+H)
function cofactor(H)
    A=one(H)+H
    det(A)*transpose(inv(A))
end
# Analytic directional derivative of the same constitutive stress, used
# for a standard optimized Gridap manual weak-form Jacobian.
function stress_tangent(H,p,dH)
    A=one(H)+H
    j=det(A)
    N=transpose(inv(A))
    C=transpose(A)⋅A
    dC=transpose(dH)⋅A+transpose(A)⋅dH
    χ=N⊙dH
    dN=-(N⋅transpose(dH)⋅N)
    a=j^(-2/3)
    da=-(2/3)*a*χ
    I1=tr(C);dI1=tr(dC)
    I2=C⊙C;dI2=2*(C⊙dC)
    R1=A-I1/3*N
    dR1=dH-dI1/3*N-I1/3*dN
    R2=A⋅C-I2/3*N
    dR2=dH⋅C+A⋅dC-dI2/3*N-I2/3*dN
    μ1*(da*R1+a*dR1) + μ2/2*(2a*da*R2+a^2*dR2) + p*j*(χ*N+dN)
end
H=TensorValue(0.1,0.02,0.01,-0.01,0.05,0.01,0.0,0.02,-0.03)
dH=TensorValue(0.2,0.1,0.0,0.0,-0.2,0.1,0.01,0.,0.05)
@assert isapprox(stress_tangent(H,0.2,dH),(stress(H+1e-6*dH,0.2)-stress(H-1e-6*dH,0.2))/(2e-6);rtol=1e-7)
println("GRIDAP model cells=",num_cells(Ω)," free dofs=",num_free_dofs(X)," threads=",Threads.nthreads());flush(stdout)
function forms(degree)
    dΩ=Measure(Ω,degree)
    println("GRIDAP RULE degree=",degree," points=",length(first(Gridap.CellData.get_cell_quadrature(dΩ).cell_weight)));flush(stdout)
    res((u,p),(v,q))=∫(∇(v)⊙(stress∘(∇(u),p)) + q*((jacdet∘∇(u))-1-p/κ))*dΩ -
                     λ[]*(∫(v⋅traction)*dΓ)
    jac((u,p),(du,dp),(v,q))=∫(∇(v)⊙(stress_tangent∘(∇(u),p,∇(du))) +
        (∇(v)⊙(cofactor∘∇(u)))*dp +
        q*(∇(du)⊙(cofactor∘∇(u))) - q*dp/κ)*dΩ
    return (res,jac)
end
function run(op,steps;label="")
    λ[]=1.
    x=zeros(num_free_dofs(X))
    uh=FEFunction(X,x)
    scale=norm(residual(op,uh))
    r,K=residual_and_jacobian(op,uh)
    ta,ts=0.,0.
    started=time_ns()
    iters=Int[]
    for step in steps
        λ[]=step/16
        for k in 0:40
            uh=FEFunction(X,x)
            t=time_ns();residual_and_jacobian!(r,K,op,uh);ta+=(time_ns()-t)*1e-9
            err=norm(r)/(λ[]*scale)
            if err<1e-7
                push!(iters,k)
                println(label," step=",step," k=",k," resid=",err," elapsed=",(time_ns()-started)*1e-9)
                flush(stdout)
                break
            end
            k==40 && error("not converged")
            t=time_ns()
            x=x-K\r
            ts+=(time_ns()-t)*1e-9
        end
    end
    return (;x,uh=FEFunction(X,x),iters,ta,ts,elapsed=(time_ns()-started)*1e-9)
end
function bench(label,op;complete=false)
    println("WARMUP ",label);flush(stdout)
    w=run(op,1:1;label="warmup "*label)
    r,K=residual_and_jacobian(op,w.uh)
    residual_and_jacobian!(r,K,op,w.uh)
    GC.gc()
    times=[@elapsed residual_and_jacobian!(r,K,op,w.uh) for _ in 1:3]
    bytes=@allocated residual_and_jacobian!(r,K,op,w.uh)
    println("ASSEMBLY ",label," median=",median(times)," bytes=",bytes," nnz=",nnz(K));flush(stdout)
    if complete && median(times)*64 < 180
        res=run(op,1:16;label)
        u,p=res.uh
        println("SUMMARY ",label," elapsed=",res.elapsed," assembly=",res.ta," solve=",res.ts,
            " updates=",sum(res.iters)," tip=",u(Point(4.,0.,0.)));flush(stdout)
        return res
    end
    complete && println("Full run omitted (estimated assembly cost >180 s): ",label)
    return w
end
res5,jac5=forms(5)
res10,jac10=forms(10)
op5=FEOperator(res5,jac5,X,Y)
op10=FEOperator(res10,jac10,X,Y)
r5=bench("manual_degree5",op5;complete=true)
r10=bench("manual_degree10",op10;complete=true)
# The standard FEOperator(res, X, Y) path computes the element-level AD
# Jacobian; measure one representative assembly rather than assuming it
# has the same cost as the explicit material Jacobian.
opad=FEOperator(res5,X,Y)
println("WARMUP automatic degree5");flush(stdout)
r,K=residual_and_jacobian(opad,r5.uh)
ra,Ka=residual_and_jacobian(op5,r5.uh)
@assert norm(r-ra)<1e-8
@assert K≈Ka
residual_and_jacobian!(r,K,opad,r5.uh)
t=@timed residual_and_jacobian!(r,K,opad,r5.uh)
println("ASSEMBLY automatic_degree5 time=",t.time," bytes=",t.bytes);flush(stdout)
