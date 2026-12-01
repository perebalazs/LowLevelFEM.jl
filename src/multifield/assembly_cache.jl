export AssemblyCache, NonlinearAssemblyCache

"""
    AssemblyCache()

Create an initially empty cache of structural CSC sparsity patterns for
ordinary linear and nonlinear weak-form integration. Supply the same object
explicitly to successive calls, for example:

```julia
c1 = AssemblyCache()
K  = ∫(Grad(P) ⋅ Grad(P); Ω="body", cache=c1)
K2 = ∫(Grad(P) ⋅ k ⋅ Grad(P); Ω="body", cache=c1)
```

The cache is populated on demand, keyed by the trial and test Problems and
the integration domain. Each assembly starts with zero numerical values;
returned matrices are independent. Changes to coefficients, solution
fields and Gauss rules do not invalidate the sparsity pattern. Clear the
cache with `empty!(c1)` after remeshing or changes to the integration
topology. Omitting `cache` (or passing `cache=nothing`) disables this
cross-call cache. It cannot be combined with `csc_matrix` or IJV assembly.
Specialized GLL and ContactGap matrix patterns are not supported. Pure
load-vector integrals accept the keyword but do not use a matrix pattern.

`NonlinearAssemblyCache()` is a backward-compatible alias.
"""
struct AssemblyCache
    patterns::Vector{Tuple{Problem,Problem,Union{Nothing,DomainSpec},SparseMatrixCSC{Float64,Int}}}
end
AssemblyCache() = AssemblyCache(Tuple{Problem,Problem,Union{Nothing,DomainSpec},SparseMatrixCSC{Float64,Int}}[])
const NonlinearAssemblyCache = AssemblyCache

Base.empty!(c::AssemblyCache) = (empty!(c.patterns); c)
_assembly_same_domain(a,b) = a === b || (a !== nothing && b !== nothing && a.kind == b.kind && a.name == b.name)

_assembly_pattern(::Nothing, Pu, Ps, dom) = build_csc_pattern(Pu,Ps;domain=dom)
function _assembly_pattern(cache::AssemblyCache, Pu, Ps, dom)
    i = findfirst(e -> e[1] === Pu && e[2] === Ps && _assembly_same_domain(e[3],dom), cache.patterns)
    if i === nothing
        K = build_csc_pattern(Pu,Ps;domain=dom)
        push!(cache.patterns,(Pu,Ps,dom,K))
        return copy(K)
    end
    return copy(cache.patterns[i][4])
end

function _check_assembly_cache(cache, assembly, csc_matrix)
    cache === nothing && return nothing
    csc_matrix === nothing ||
        throw(ArgumentError("Use either cache or csc_matrix, not both."))
    assembly === :csc ||
        throw(ArgumentError("AssemblyCache requires assembly=:csc."))
    return nothing
end

function _check_cache_operators(cache, ops...)
    cache === nothing && return nothing
    any(_preserve_csc_pattern,ops) &&
        throw(ArgumentError("AssemblyCache does not support specialized operator patterns such as ContactGap; use the operator-specific pattern or cache=nothing."))
    return nothing
end
