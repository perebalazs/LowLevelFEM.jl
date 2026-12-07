using LowLevelFEM, ForwardDiff, LinearAlgebra, Serialization
BLAS.set_num_threads(1)
include("llfem_setup.jl");include("llfem_energy.jl")
loadSteps,maxiter,tol=100,20,1e-7
Δλ_min,Δλ_max=1e-4,2.0/loadSteps
const cache=AssemblyCache(; geometry=true)
u0=vectorField(U,"body",[0.,0.,0.]);p0=scalarField(Q,"body",0.)
println("LLFEM SETUP n=",n," order=",order," threads=",Threads.nthreads());flush(stdout)
function llfem_forms(u,p,λ)
    began=time()
    r,Ki=∫(G'⋅P(G(u),Q(p))+Q⋅c(G(u),Q(p));Ω="body",gauss=:full,cache,threads=1)
    f,Ke=∫(U⋅t(G(u),ty,tz);Γ="right",gauss=:full,at=(u,p),cache,threads=1)
    f,Ki-λ*Ke,λ*f-r,time()-began
end
cold_started=time();f,K,R,_=llfem_forms(u0,p0,0.)
cold_assembly_seconds=time()-cold_started
free_dof_count=size(LowLevelFEM.prepare_multifield_system(K,R,support).A,1)
println("COLD ASSEMBLY ",cold_assembly_seconds);flush(stdout)
# Warm system preparation, the reduced solve and deformed-state AD.
warm_started=time()
let u=copy(u0),p=copy(p0)
    for _ in 1:2
        f,K,R,_=llfem_forms(u,p,.01)
        prep=LowLevelFEM.prepare_multifield_system(K,R,support)
        Xfree=LowLevelFEM._solve_prepared_system(K,prep)
        du,dp=LowLevelFEM.reconstruct_multifield_solution(Xfree,prep)
        u,p=u+du,p+dp
    end
end
warmup_seconds=time()-warm_started
println("WARMUP ",warmup_seconds);flush(stdout)
function benchmark_llfem()
    u,p=copy(u0),copy(p0)
    λ,Δλ=0.,1/loadSteps
    loads,iterations,residuals=[0.],Int[],Float64[]
    # Charge preparation to the linear stage when the iteration takes a correction.
    rejected=0;assembly=0.;preparation=0.;linear_with_preparation=0.
    started=time()
    while λ<1.
        trial=min(λ+Δλ,1.);old_u,old_p=copy(u),copy(p);converged=false
        print(length(loads),": ",round(100trial;digits=2),"%-(")
        try
            for j in 0:maxiter
                f,K,R,elapsed=llfem_forms(u,p,trial);assembly+=elapsed
                began=time();prep=LowLevelFEM.prepare_multifield_system(K,R,support);prep_time=time()-began
                err=norm(prep.B)/max(norm((trial*f).a),1e-12)
                if err<tol || j==maxiter || !isfinite(err)
                    preparation+=prep_time
                    if err<tol
                        converged=true;push!(iterations,j);push!(residuals,err)
                    end
                    break
                end
                j>0 && print(",");print(j+1)
                began=time()
                Xfree=LowLevelFEM._solve_prepared_system(K,prep)
                du,dp=LowLevelFEM.reconstruct_multifield_solution(Xfree,prep)
                linear_with_preparation+=prep_time+(time()-began)
                u,p=u+du,p+dp
            end
        catch e
            e isa DomainError || rethrow()
        end
        if converged
            λ=trial;push!(loads,λ);Δλ=min(1.1Δλ,Δλ_max);println(")✓")
        else
            u,p=old_u,old_p;rejected+=1;println(")↯")
            Δλ<=Δλ_min && error("minimum load increment")
            Δλ=max(Δλ/1.3,Δλ_min)
        end
        flush(stdout)
    end
    elapsed=time()-started
    points=[(x,y,z) for x in (0.25,2.3,5.1,7.7,9.8), y in (.17,.53,.83), z in (.19,.61,.89)]
    disp=[probe(u,pt...) for pt in points];pressure=[probe(p,pt...) for pt in points]
    result=(;name="LLFEM",n,order,version=string(Base.pkgversion(LowLevelFEM)),
        julia_version=string(VERSION),julia_threads=Threads.nthreads(),blas_threads=BLAS.get_num_threads(),
        elapsed,assembly,preparation,linear_with_preparation,loads,iterations,residuals,rejected,
        tip=probe(u,10.,1.,1.),pressure_range=extrema(p.a),points,disp,pressure,
        free_dofs=free_dof_count)
    serialize(joinpath(@__DIR__,"llfem_result.jls"),result)
    println("SUMMARY ",(;result.elapsed,result.assembly,result.preparation,result.linear_with_preparation,
        steps=length(iterations),corrections=sum(iterations),rejected,tip=result.tip,pressure_range=result.pressure_range,
        maximum_residual=maximum(residuals),free_dofs=result.free_dofs));flush(stdout)
    result
end
result=merge(benchmark_llfem(),(;cold_assembly_seconds,warmup_seconds))
serialize(joinpath(@__DIR__,"llfem_result.jls"),result)
open(joinpath(@__DIR__,"llfem_summary.txt"),"w") do io
    show(io,MIME"text/plain"(),result)
end
