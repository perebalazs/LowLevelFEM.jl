using LowLevelFEM, ForwardDiff, LinearAlgebra, StaticArrays, Statistics
BLAS.set_num_threads(1)
const L,h=4.,1.
structured_box_mesh(lx=L,ly=h,lz=h,y0=-h/2,z0=-h/2,n=3,order=2)
const mat=Material("body")
const U=Field([mat];type=:VectorField,dim=3,fieldName=:u)
const Q=Field([mat];type=:ScalarField,dim=3,fieldName=:p,reducedOrder=true)
const support=[BoundaryCondition("left";field=U,ux=0.,uy=0.,uz=0.)]
const fu=∫(U⋅[0.,0.,-0.02];Γ="right")
const fp=∫(Q⋅0.;Ω="body")
const f0=SystemVector([fu,fp])
const u0=vectorField(U,"body",[0.,0.,0.])
const p0=scalarField(Q,"body",0.)
const μ,ν=1.,0.495
const κ=2μ*(1+ν)/(3*(1-2ν))
const μ1,μ2=0.6μ,0.4μ
const G=Grad(U)
deformation(g)=I+transpose(reshape(g,3,3))
J(g)=det(deformation(g))
function ψiso(g)
    F=deformation(g)
    j=det(F)
    C̄=(F'*F)/j^(2/3)
    μ1/2*(tr(C̄)-3)+μ2/8*(sum(abs2,C̄)-3)
end
const P=Nonlinear((g,p)->ForwardDiff.gradient(x->ψiso(x)+p*(J(x)-1),g))
const c=Nonlinear(g->J(g)-1)

deformation_static(g)=I+transpose(SMatrix{3,3}(g))
Jstatic(g)=det(deformation_static(g))
function ψiso_static(g)
    F=deformation_static(g)
    j=det(F)
    C̄=(F'*F)/j^(2/3)
    μ1/2*(tr(C̄)-3)+μ2/8*(sum(abs2,C̄)-3)
end
const Pstatic=Nonlinear((g,p)->ForwardDiff.gradient(x->ψiso_static(x)+p*(Jstatic(x)-1),g))
const cstatic=Nonlinear(g->Jstatic(g)-1)
function Piola(g,p)
    F=deformation_static(g)
    j=det(F)
    C=F'*F
    FinvT=inv(F)'
    a=j^(-2/3)
    m=μ1*a*(F-tr(C)/3*FinvT) + μ2/2*a^2*(F*C-sum(abs2,C)/3*FinvT) + p*j*FinvT
    return vec(transpose(m))
end
const PA=Nonlinear(Piola)
g=[0.1,0.02,0.01,-0.01,0.05,0.01,0.0,0.02,-0.03]
@assert P(g,0.1)≈Pstatic(g,0.1)≈PA(g,0.1)
const cache=NonlinearAssemblyCache()
function rK(u,p,law,vol,rule)
    ∫(G'⋅law(G(u),Q(p)) + Q⋅vol(G(u)) - Q⋅(1/κ)⋅Q;
      Ω="body",gauss=rule,cache)
end
types,tags,_=gmsh.model.mesh.getElements(3)
et=first(types)
_,_,order,_,_,_=gmsh.model.mesh.getElementProperties(et)
for rule in (:full,5)
    name=LowLevelFEM._weakform_integration_rule(et,order,rule)
    _,w=gmsh.model.mesh.getIntegrationPoints(et,name)
    println("RULE ",rule," ",name," points=",length(w)," cells=",length(first(tags)))
end
println("THREADS ",Threads.nthreads());flush(stdout)
function run(law,vol,rule,steps;label="")
    u,p=copy(u0),copy(p0)
    iters=Int[]
    errors=Float64[]
    ta,tp,ts=0.,0.,0.
    started=time_ns()
    nr=0
    for step in steps
        f=(step/16)*f0
        scale=norm(f.a)
        for k in 0:40
            t=time_ns();r,K=rK(u,p,law,vol,rule);ta+=(time_ns()-t)*1e-9
            R=f-r
            t=time_ns()
            prepared=LowLevelFEM.prepare_multifield_system(K,R,support)
            tp+=(time_ns()-t)*1e-9
            nr=size(prepared.A,1)
            err=norm(prepared.B)/scale
            if err<1e-7
                push!(iters,k);push!(errors,err)
                println(label," step=",step," k=",k," resid=",err," elapsed=",(time_ns()-started)*1e-9);flush(stdout)
                break
            end
            k==40 && error("not converged")
            t=time_ns()
            du,dp=solveField(K,R;support)
            ts+=(time_ns()-t)*1e-9
            u=u+du;p=p+dp
        end
    end
    return (;u,p,ta,tp,ts,nr,iters,errors,elapsed=(time_ns()-started)*1e-9)
end
function bench(label,law,vol,rule;complete=false)
    println("WARMUP ",label);flush(stdout)
    w=run(law,vol,rule,1:1;label="warmup "*label)
    r,K=rK(w.u,w.p,law,vol,rule)
    GC.gc()
    times=[@elapsed rK(w.u,w.p,law,vol,rule) for _ in 1:3]
    b=@allocated rK(w.u,w.p,law,vol,rule)
    println("ASSEMBLY ",label," median=",median(times)," bytes=",b," reduced_dofs=",w.nr," nnz=",nnz(K.A))
    flush(stdout)
    if complete
        res=run(law,vol,rule,1:16;label)
        println("SUMMARY ",label," elapsed=",res.elapsed," assembly=",res.ta," prep=",res.tp,
            " solve=",res.ts," updates=",sum(res.iters)," tip=",probe(res.u,L,0.,0.)," maxresid=",maximum(res.errors))
        flush(stdout)
        return res
    end
    return w
end
using SparseArrays
# Compare the actual user's formulation with common quadrature and the
# same formula in StaticArrays, and an analytical first Piola derivative.
ref=bench("dynamic_gauss5",P,c,5;complete=true)
full=bench("dynamic_full",P,c,:full;complete=true)
stat=bench("static_full",Pstatic,cstatic,:full;complete=true)
ana=bench("analytic_full",PA,cstatic,:full;complete=true)
println("RELATIVE full_vs_gauss5 ",norm(full.u.a-ref.u.a)/norm(ref.u.a))
println("RELATIVE static_vs_dynamic_full ",norm(stat.u.a-full.u.a)/norm(full.u.a))
println("RELATIVE analytic_vs_dynamic_full ",norm(ana.u.a-full.u.a)/norm(full.u.a))
flush(stdout)
gmsh.finalize()
