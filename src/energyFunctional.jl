export EnergyFunctional, δ, δ2, δ², δ_δ2, variations

# Only the derivative paths require the ForwardDiff extension.
function _potential_variations! end
function _potential_gradient_workspace end
function _potential_gradient! end

const _EnergyOperator = Union{Problem,OpApplied,MatrixChain,ChainSum,ChainSumTerm}

struct _EnergyDensity{F,A}
    model::Problem
    fun::F
    args::A
end

function _energy_density(law, args)
    model = nothing
    for arg in args
        arg isa _NonlinearArgument &&
            throw(ArgumentError("Use either bare operators or operators applied to current fields throughout a Potential."))
        arg isa _EnergyOperator || continue
        op = arg isa Problem ? Id(arg) : arg
        for term in _side_terms(op)
            a, _ = _op_and_mats(term.chain)
            model === nothing && (model = a.P)
            a.P === model || throw(ArgumentError("Energy functionals currently require a single field."))
        end
    end
    return _EnergyDensity(model, law.fun, args)
end

struct _EnergyIntegral{D,W,G}
    density::D
    domain::Union{Nothing,DomainSpec}
    weight::W
    gauss::G
    workers::Int
    cache::Union{Nothing,AssemblyCache}
end

"""
    Π = ∫(ψ(G); Ω="body", gauss=:auto, weight=nothing, threads=:auto,
          cache=nothing, quadratic=false)

Create a single-field energy functional from a [`Potential`](@ref) applied to
bare operators. Use the field descriptor itself for its value, e.g.
`ψ(U, Grad(U))`. Fixed coefficients may also be arguments. Each integral
keeps its domain (`Ω` or `Γ`), quadrature and assembly settings. Add, subtract
and scale integrals to form the total potential. Clear a shared cache after
remeshing, as for ordinary weak forms.

`Π(u)` evaluates the scalar energy without AD. Load ForwardDiff to evaluate
[`δ`](@ref), [`δ2`](@ref), [`δ_δ2`](@ref) or [`variations`](@ref).
Passing applied operators instead, e.g. `∫(ψ(G(u)); Ω="body")`, still
assembles the residual and tangent immediately.

Set `quadratic=true` to declare that the density is at most quadratic in
the unknown (including constant and affine terms). This is a user assertion
for [`solveField`](@ref), not a numerical test.
"""
struct EnergyFunctional{T<:Tuple}
    model::Problem
    terms::T
    quadratic::Bool
end

function ∫(d::_EnergyDensity; Ω=nothing, Γ=nothing, weight=nothing, gauss=:auto,
           threads=:auto, cache::Union{Nothing,AssemblyCache}=nothing, quadratic::Bool=false)
    term = _EnergyIntegral(d, _domain_spec(; Ω, Γ), weight, gauss, resolve_num_threads(threads), cache)
    return EnergyFunctional(d.model, (term,), quadratic)
end

function +(a::EnergyFunctional, b::EnergyFunctional)
    a.model === b.model || throw(ArgumentError("All energy integrals must use the same field."))
    return EnergyFunctional(a.model, (a.terms..., b.terms...), a.quadratic && b.quadratic)
end

function *(c::Real, Π::EnergyFunctional)
    terms = map(Π.terms) do t
        _EnergyIntegral(t.density, t.domain, _nl_weight(t.weight, c), t.gauss, t.workers, t.cache)
    end
    return EnergyFunctional(Π.model, terms, Π.quadratic)
end
*(Π::EnergyFunctional, c::Real) = c * Π
-(Π::EnergyFunctional) = -1.0 * Π
-(a::EnergyFunctional, b::EnergyFunctional) = a + (-b)

function _energy_term(t::_EnergyIntegral, u, mode)
    args = map(a -> a isa _EnergyOperator ? a(u) : a, t.density.args)
    term = _NonlinearTerm(nothing, _NonlinearResponse(t.density.fun, args))
    return _assemble_nonlinear_term(term, t.domain, t.weight, t.gauss, t.workers, t.cache, mode)
end

function _evaluate_energy(Π, u, mode)
    P = Π.model
    u.model === P || throw(ArgumentError("The nodal field must belong to the energy functional's field descriptor."))
    mode !== :energy && Base.get_extension(@__MODULE__, :LowLevelFEMForwardDiffExt) === nothing &&
        error("Energy variations require ForwardDiff. Load it with `using ForwardDiff`.")
    energy = 0.0
    residual = tangent = nothing
    for t in Π.terms
        _, _, rs, blocks, value = _energy_term(t, u, mode)
        energy += value
        if rs !== nothing
            if residual === nothing
                residual = only(rs)
            else
                residual .+= only(rs)
            end
        end
        if blocks !== nothing
            # A dead load has a zero Hessian. Avoid copying a large stiffness
            # matrix just to add an empty boundary block.
            block = only(blocks)
            if tangent === nothing || nnz(tangent) == 0
                tangent = block
            elseif nnz(block) != 0
                tangent += block
            end
        end
    end
    mode === :energy && return energy
    r = residual === nothing ? nothing : typeof(u)([], reshape(residual, :, 1), [0], [], 1, u.type, P)
    K = tangent === nothing ? nothing : SystemMatrix(tangent, P, P)
    mode === :residual && return r
    mode === :tangent && return K
    mode === :both && return r, K
    return energy, r, K
end

(Π::EnergyFunctional)(u::_NonlinearField) = _evaluate_energy(Π, u, :energy)

struct _Variation{M,F}
    functional::F
end
(v::_Variation{M})(u::_NonlinearField) where M = _evaluate_energy(v.functional, u, M)

"""Return the first variation. `δ(Π)(u)` assembles the nodal residual using gradient AD."""
δ(Π::EnergyFunctional) = _Variation{:residual,typeof(Π)}(Π)

"""Return the second variation. `δ2(Π)(u)` assembles only the tangent system matrix."""
δ2(Π::EnergyFunctional) = _Variation{:tangent,typeof(Π)}(Π)
const δ² = δ2
δ(v::_Variation{:residual}) = δ2(v.functional)

"""Return the joint variation operator. `δ_δ2(Π)(u)` assembles `(r, K)` together."""
δ_δ2(Π::EnergyFunctional) = _Variation{:both,typeof(Π)}(Π)

"""Evaluate `(energy, r, K)` in one quadrature pass per integral using the same AD result."""
variations(Π::EnergyFunctional, u::_NonlinearField) = _evaluate_energy(Π, u, :all)

"""
    solveField(Π::EnergyFunctional; linear=Π.quadratic, support, kwargs...)

Find a stationary point of an at most quadratic potential by solving
`K*u = -δ(Π)(0)` once. Declare each integral with `quadratic=true` or pass
`linear=true` here to assert that the total potential is at most quadratic.
Do not use this assertion for a nonlinear problem.

The energy and its derivatives use global components. The ordinary linear
solver handles prescribed values, MPCs, local coordinate systems, spectral
basis transformations and all other linear solver options.
"""
function solveField(Π::EnergyFunctional; linear::Bool=Π.quadratic, kwargs...)
    linear || throw(ArgumentError(
        "The linear solver requires an at most quadratic potential. " *
        "If this holds, pass linear=true or declare each integral with quadratic=true."))
    P = Π.model
    u0 = _nl_field(P, zeros(ndofs(P)), IdDict())
    r, K = δ_δ2(Π)(u0)
    r.a .*= -1
    return solveField(K, Global(r); kwargs...)
end
