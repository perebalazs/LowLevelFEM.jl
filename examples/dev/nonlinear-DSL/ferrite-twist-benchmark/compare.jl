using Serialization, LinearAlgebra, Printf

root = isempty(ARGS) ? (@__DIR__) : ARGS[1]
llfem = deserialize(joinpath(root,"llfem","llfem_result.jls"))
llfem_micro = deserialize(joinpath(root,"llfem","micro.jls"))
ferrite_data = deserialize(joinpath(root,"ferrite","ferrite-result.jls"))
ferrite, ferrite_micro = ferrite_data.result, ferrite_data.micro
@assert ferrite.n == llfem.n && ferrite.order == llfem.order == 2
@assert ferrite.free_dofs == llfem.free_dofs
@assert ferrite.loads == llfem.loads && ferrite.iterations == llfem.iterations
@assert ferrite.rejected == llfem.rejected == 0
@assert maximum(ferrite.residuals)<1e-7 && maximum(llfem.residuals)<1e-7
@assert ferrite.points == llfem.points
u_error = maximum(norm(a-b) for (a,b) in zip(ferrite.disp,llfem.disp))
p_error = maximum(abs.(ferrite.pressure-llfem.pressure))
@assert max(u_error,p_error) < 1e-8
@assert norm(ferrite.tip-llfem.tip)<1e-9

open(joinpath(root,"timing.csv"),"w") do io
    println(io,"implementation,version,n,order,free_dofs,first_assembly_seconds,warmup_seconds,newton_seconds,assembly_seconds,linear_stage_seconds,extra_residual_preparation_seconds,micro_assembly_seconds,micro_allocated_bytes,accepted_steps,newton_corrections,rejected_steps,max_relative_residual")
    for (r,m,linear,extra) in ((llfem,llfem_micro,llfem.linear_with_preparation,llfem.preparation),
                              (ferrite,ferrite_micro,ferrite.linear,0.))
        println(io,join([r.name,r.version,r.n,r.order,r.free_dofs,r.cold_assembly_seconds,r.warmup_seconds,
            r.elapsed,r.assembly,linear,extra,m.seconds,m.bytes,length(r.iterations),sum(r.iterations),
            r.rejected,maximum(r.residuals)],","))
    end
end
open(joinpath(root,"comparison.txt"),"w") do io
    for (r,m) in ((llfem,llfem_micro),(ferrite,ferrite_micro))
        @printf(io,"%s %s: Newton %.3f s; összeállítás összesen %.3f s; rögzített állapot %.3f ms, %.3f MB/hívás\n",
                r.name,r.version,r.elapsed,r.assembly,1000*m.seconds,m.bytes/1e6)
    end
    @printf(io,"LLFEM/Ferrite Newton-idő: %.2f; rögzített összeállítási idő: %.2f\n",
            llfem.elapsed/ferrite.elapsed,llfem_micro.seconds/ferrite_micro.seconds)
    println(io,"$(length(ferrite.iterations)) teherlépés, $(sum(ferrite.iterations)) korrekció, $(ferrite.rejected) visszalépés.")
    @printf(io,"%d ponton max |Δu|=%.3g és max |Δp|=%.3g. Ferrite iránymenti tangens relatív hibája: %.3g.\n",
            length(ferrite.points),u_error,p_error,ferrite_micro.tangent_error)
    println(io,"Egy szál, 27/9 Gauss-pont elemenként/felületenként, adaptív Newton. A rögzített állapot ideje 9 hívás mediánja.")
    println(io,"Ferrite: közös ForwardDiff-Hessian a mixed energiára, újrahasznált helyi és globális tömbök, közvetlen Q1 nyomástér.")
    println(io,"LLFEM: meglévő DSL, AssemblyCache(; geometry=true) és változatlan solveField út.")
end
print(read(joinpath(root,"comparison.txt"),String))
