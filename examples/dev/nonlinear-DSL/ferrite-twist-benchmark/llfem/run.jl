include("llfem_benchmark.jl")
using Statistics
function micro()
    u = vectorField(U,"body",[(x,y,z)->-.001*x, (x,y,z)->-.03*x*(z-.5), (x,y,z)->.03*x*(y-.5)])
    p = scalarField(Q,"body",(x,y,z)->.1*x*(y-z))
    λ = .37
    llfem_forms(u,p,λ)
    GC.gc()
    seconds = median([@elapsed llfem_forms(u,p,λ) for _ in 1:9])
    bytes = @allocated llfem_forms(u,p,λ)
    (;seconds,bytes)
end
micro_result=micro()
println("ASSEMBLY MICRO ",micro_result)
serialize(joinpath(@__DIR__,"micro.jls"),micro_result)
