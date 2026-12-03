using Gridap, ForwardDiff, LinearAlgebra, Serialization
BLAS.set_num_threads(1)
for i in (2,4,6,8,10,12)
    println("BEGIN CELL ",i);flush(stdout)
    start=time()
    include("cell_"*lpad(i,2,'0')*".jl")
    println("END CELL ",i," seconds=",round(time()-start;digits=3));flush(stdout)
end
@assert last(λs)==1. && maximum(residuals)<tol
@assert length(xx)==length(λs)==length(iterations)+1
@assert num_free_dofs(X)==9316
points=[(a,b,c) for a in (0.25,2.3,5.1,7.7,9.8), b in (.17,.53,.83), c in (.19,.61,.89)]
disp=[collect(get_array(uh(Point(pt...)))) for pt in points]
pressure=[ph(Point(pt...)) for pt in points]
result=(;name="Gridap",n,order,version=string(Base.pkgversion(Gridap)),julia_version=string(VERSION),
    julia_threads=Threads.nthreads(),blas_threads=BLAS.get_num_threads(),jacobian_mode,
    elapsed=newton_seconds,assembly=assembly_seconds,linear=linear_seconds,scale=scale_seconds,
    cold_assembly_seconds,warmup_seconds,loads=λs,iterations,residuals,rejected,
    tip=collect(get_array(results.tip_corner_displacement)),pressure_range=results.pressure_range,points,disp,pressure,
    free_dofs=num_free_dofs(X))
serialize(joinpath(@__DIR__,"gridap_result.jls"),result)
println("SUMMARY ",results)
