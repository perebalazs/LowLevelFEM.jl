include("common.jl")
using ForwardDiff, LinearAlgebra, StaticArrays

# Independent inextensible beam reference for an upward dead force.
# s, x and y are normalized by L. Integrate backward from the free end,
# where the moment is zero, and shoot for zero rotation at the clamp.
function elastica_tip(q)
    rhs(w) = SVector(w[2],-q*cos(w[1]),cos(w[1]),sin(w[1]))
    function at_clamp(θ)
        w = SVector(θ,0.0,0.0,0.0)
        ds = -1/200
        for _ in 1:200
            k1 = rhs(w)
            k2 = rhs(w + ds/2*k1)
            k3 = rhs(w + ds/2*k2)
            k4 = rhs(w + ds*k3)
            w += ds/6*(k1 + 2k2 + 2k3 + k4)
        end
        return w
    end
    lo, hi = 0.0, Float64(π/2)
    at_clamp(lo)[1] <= 0 <= at_clamp(hi)[1] || error("Elastica rotation is not bracketed.")
    for _ in 1:40
        mid = (lo+hi)/2
        if at_clamp(mid)[1] < 0
            lo = mid
        else
            hi = mid
        end
    end
    w = at_clamp((lo+hi)/2)
    return SVector(-w[3],-w[4])
end

function cantilever_tips(nx, loads)
    L, h, E = 1.0, 0.05, 1000.0
    structured_rect_mesh(; lx=L, ly=h, y0=-h/2, nx, ny=2, order=2)
    mat = Material("body"; E, ν=0.0)
    U = Field([mat]; type=:VectorField, dim=2, fieldName=:u)
    G = Grad(U)
    energy = Potential() do g
        F = I + transpose(SMatrix{2,2}(g))
        return mat.μ*((sum(abs2,F)-2)/2-log(det(F)))
    end
    support = [BoundaryCondition("left"; field=U, ux=0.0, uy=0.0)]
    free = freeDoFs(U,support)
    unit_load = ∫(U ⋅ [0.0,1/h]; Γ="right", threads=1)
    EI = E*h^3/12
    cache = AssemblyCache()
    u = vectorField(U,"body",[0.0,0.0,0.0])
    tips = SVector{2,Float64}[]
    for (i,q) in enumerate(loads)
        f = (q*EI/L^2)*unit_load
        scale = norm(f.a[free,1])
        for k in 0:20
            r,K = ∫(energy(G(u)); Ω="body", cache, threads=1)
            R = f-r
            norm(R.a[free,1]) <= 1e-8*scale && break
            k == 20 && error("FAIL: no convergence on mesh $nx at PL²/EI = $q")
            u += solveField(K,R; support)
        end
        if i % 10 == 0
            d = probe(u,L,0.0,0.0)
            push!(tips,SVector(1+d[1]/L,d[2]/L))
        end
    end
    return tips
end

function large_displacement_cantilever()
    loads = range(2.5/40,2.5;length=40)
    samples = loads[10:10:end]
    reference = elastica_tip.(samples)
    coarse, fine = cantilever_tips(16,loads), cantilever_tips(32,loads)
    println("  PL²/EI     x/L (16)     y/L (16)     x/L (32)     y/L (32)     x/L (ref)    y/L (ref)")
    for (q,a,b,c) in zip(samples,coarse,fine,reference)
        @printf("  %6.3f   %10.6f   %10.6f   %10.6f   %10.6f   %10.6f   %10.6f\n",q,a...,b...,c...)
    end
    check_limit("max fine-grid distance from elastica tip / L", maximum(norm.(fine-reference)),0.02)
    check_limit("max distance between FEM tips / L", maximum(norm.(fine-coarse)),0.01)
end

run_benchmark(large_displacement_cantilever,"Large-displacement cantilever under a transverse dead load")
