using Serialization, LinearAlgebra, DelimitedFiles
root=@__DIR__
ll=deserialize(joinpath(root,"llfem/llfem_result.jls"))
grid=deserialize(joinpath(root,"gridap/gridap_result.jls"))
fer=deserialize(joinpath(root,"ferrite/ferrite-result.jls"))
ferrite=fer.result
raw,_=readdlm(joinpath(root,"fenicsx/samples.csv"),',',Float64;header=true)
fen=Dict(Tuple(row[1:3]) => row[4:7] for row in eachrow(raw))
@assert length(fen)==length(ll.points)==45
for r in (ll,grid,ferrite)
    @assert r.n==3 && r.order==2 && r.free_dofs==9316
    @assert r.loads==ll.loads && r.iterations==ll.iterations && r.points==ll.points
    @assert r.rejected==ll.rejected && maximum(r.residuals)<1e-7
end
@assert grid.julia_threads==ll.julia_threads==grid.blas_threads==ll.blas_threads==1
open(joinpath(root,"julia-timing.tsv"),"w") do io
    println(io,"implementation\tversion\tnewton_seconds\tassembly_seconds\tlinear_stage_seconds\textra_seconds\tfirst_assembly_seconds\twarmup_seconds\tsteps\tcorrections\trejected\tmax_residual")
    for (r,linear,extra) in ((ll,ll.linear_with_preparation,ll.preparation),(grid,grid.linear,grid.scale),(ferrite,ferrite.linear,0.))
        println(io,join([r.name,r.version,r.elapsed,r.assembly,linear,extra,r.cold_assembly_seconds,
            r.warmup_seconds,length(r.iterations),sum(r.iterations),r.rejected,maximum(r.residuals)],'\t'))
    end
end
open(joinpath(root,"field-errors.tsv"),"w") do io
    println(io,"pair\tmax_displacement_norm_difference\tmax_pressure_difference")
    for r in (grid,ferrite)
        du=maximum(norm(a-b) for (a,b) in zip(ll.disp,r.disp))
        dp=maximum(abs.(ll.pressure-r.pressure))
        @assert du<1e-8 && dp<1e-8 && norm(ll.tip-r.tip)<1e-9
        println(io,join(["LLFEM–"*r.name,du,dp],'\t'))
    end
    du=maximum(norm(u-fen[pt][1:3]) for (u,pt) in zip(ll.disp,ll.points))
    dp=maximum(abs(p-fen[pt][4]) for (p,pt) in zip(ll.pressure,ll.points))
    @assert du<1e-8 && dp<1e-8
    println(io,join(["LLFEM–FEniCSx",du,dp],'\t'))
end
open(joinpath(root,"loads.tsv"),"w") do io
    println(io,"load\tcorrections")
    for (l,it) in zip(ll.loads[2:end],ll.iterations)
        println(io,l,'\t',it)
    end
end
println("ALL FIELD AND LOAD CHECKS PASSED")
