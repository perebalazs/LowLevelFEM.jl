export AssemblyCache, NonlinearAssemblyCache

struct _NonlinearElementGeometry
    jacobians::Matrix{Float64}
    gradients::Matrix{Float64}
    integration_weights::Vector{Float64}
end

struct _NonlinearGeometryBatch
    coordinates::Matrix{Float64}
    connectivity::Vector{Csize_t}
    elements::Vector{_NonlinearElementGeometry}
end

# Model name, problem dimension, entity dimension/tag, element type, rule.
const _NonlinearGeometryKey = Tuple{String,Int,Int,Int,Int,Union{String,Symbol}}
const _NonlinearGeometryCache = Dict{_NonlinearGeometryKey,_NonlinearGeometryBatch}
const _AssemblyPattern = Tuple{Problem,Problem,Union{Nothing,DomainSpec},
                               SparseMatrixCSC{Float64,Int},Union{Nothing,_AssemblyGroups}}
const _AssemblyPatterns = Vector{_AssemblyPattern}

"""
    AssemblyCache(; geometry=true)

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
fields and integration rules do not invalidate the sparsity pattern. Clear the
cache with `empty!(c1)` after remeshing within the same geometric entities.
Changes to the entities in a physical group refresh the corresponding
patterns automatically. Omitting `cache` (or passing `cache=nothing`) disables this
cross-call cache. It cannot be combined with `csc_matrix` or IJV assembly.
Specialized ContactGap matrix patterns are not supported. Pure
load-vector integrals accept the keyword but do not use a matrix pattern.

By default, nonlinear weak forms also retain reference Jacobians,
transformed basis gradients and integration weights. Terms on the same mesh
entities and with the same quadrature rule share these data across calls.
Different rules use separate entries. Use `geometry=false` to retain only
sparsity patterns and reduce memory use. Coefficients and current-state
responses are evaluated on each call. Use `empty!(c1)` to clear both parts
of the cache.

`NonlinearAssemblyCache()` is a backward-compatible alias.
"""
struct AssemblyCache
    patterns::_AssemblyPatterns
    geometry::Union{Nothing,_NonlinearGeometryCache}
end
AssemblyCache(; geometry::Bool=true) =
    AssemblyCache(_AssemblyPatterns(), geometry ? _NonlinearGeometryCache() : nothing)
AssemblyCache(patterns) = AssemblyCache(patterns, nothing)
function AssemblyCache(patterns::AbstractVector, geometry::Union{Nothing,_NonlinearGeometryCache})
    # Entries supplied without entity lists are rebuilt on first use.
    return AssemblyCache(_AssemblyPattern[(entry..., nothing) for entry in patterns], geometry)
end
const NonlinearAssemblyCache = AssemblyCache

function Base.empty!(c::AssemblyCache)
    empty!(c.patterns)
    c.geometry === nothing || empty!(c.geometry)
    return c
end
_assembly_same_domain(a,b) = a === b || (a !== nothing && b !== nothing && a.kind == b.kind && a.name == b.name)

_assembly_pattern(::Nothing, Pu, Ps, dom, groups) =
    build_csc_pattern(Pu,Ps;domain=dom,_entity_groups=groups)

function _assembly_pattern(cache::AssemblyCache, Pu, Ps, dom, groups)
    i = findfirst(e -> e[1] === Pu && e[2] === Ps && _assembly_same_domain(e[3],dom), cache.patterns)
    if i !== nothing && cache.patterns[i][5] == groups
        return copy(cache.patterns[i][4])
    end
    K = build_csc_pattern(Pu,Ps;domain=dom,_entity_groups=groups)
    entry = (Pu,Ps,dom,K,groups)
    if i === nothing
        push!(cache.patterns,entry)
    else
        cache.patterns[i] = entry
    end
    return copy(K)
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
