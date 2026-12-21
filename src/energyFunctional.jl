export EnergyFunctional, δ, δ2, δ², δ_δ2, variations

# Only the derivative paths require the ForwardDiff extension.
function _potential_variations! end
function _potential_gradient_workspace end
function _potential_gradient! end

const _EnergyOperator = Union{Problem,OpApplied,MatrixChain,ChainSum,ChainSumTerm}

struct _EnergyInput{O}
    op::O
    model::Problem
end

struct _EnergyDensity{F,A}
    problems::Vector{Problem}
    fun::F
    args::A
end

function _energy_density(law, args)
    problems = Problem[]
    inputs = map(args) do arg
        arg isa _NonlinearArgument &&
            throw(ArgumentError("Use either bare operators or operators applied to current fields throughout a Potential."))
        arg isa _EnergyOperator || return arg
        op = arg isa Problem ? Id(arg) : arg
        parts = _side_terms(op)
        P = first(_op_and_mats(first(parts).chain)).P
        for part in parts
            a, _ = _op_and_mats(part.chain)
            a.P === P || throw(ArgumentError("Pass operators on different fields as separate arguments of Potential."))
        end
        _nl_push_problem!(problems, P)
        _EnergyInput(op, P)
    end
    return _EnergyDensity(problems, _assembly_law(law), inputs)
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

Create an energy functional from a [`Potential`](@ref) applied to
bare operators. Use the field descriptor itself for its value, e.g.
`ψ(U, Grad(U))`. Fixed coefficients may also be arguments. Each integral
keeps its domain (`Ω` or `Γ`), quadrature and assembly settings.
For several fields, e.g. `ψ(Grad(U), Q)`, pass one nodal state per field
in order of first appearance across the integrals. The variations then
return a `SystemVector` and a block `SystemMatrix`, including all couplings.
Add, subtract and scale integrals to form the total potential. Clear a shared cache after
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
    model::Union{Problem,Nothing}
    problems::Vector{Problem}
    terms::T
    quadratic::Bool

    function EnergyFunctional(problems, terms::T, quadratic) where {T<:Tuple}
        P = first(problems)
        all(Q -> Q.name == P.name && Q.dim == P.dim && Q.non == P.non, problems) ||
            throw(ArgumentError("Energy fields must share a mesh and spatial dimension."))
        new{T}(length(problems) == 1 ? P : nothing, problems, terms, quadratic)
    end
end

function ∫(d::_EnergyDensity; Ω=nothing, Γ=nothing, weight=nothing, gauss=:auto,
           threads=:auto, cache::Union{Nothing,AssemblyCache}=nothing, quadratic::Bool=false)
    term = _EnergyIntegral(d, _domain_spec(; Ω, Γ), weight, gauss, resolve_num_threads(threads), cache)
    return EnergyFunctional(d.problems, (term,), quadratic)
end

function _energy_problems(a, b)
    problems = copy(a.problems)
    for P in b.problems
        _nl_push_problem!(problems, P)
    end
    return problems
end

function +(a::EnergyFunctional, b::EnergyFunctional)
    return EnergyFunctional(_energy_problems(a,b), (a.terms..., b.terms...), a.quadratic && b.quadratic)
end

function *(c::Real, Π::EnergyFunctional)
    terms = map(Π.terms) do t
        _EnergyIntegral(t.density, t.domain, _nl_weight(t.weight, c), t.gauss, t.workers, t.cache)
    end
    return EnergyFunctional(Π.problems, terms, Π.quadratic)
end
*(Π::EnergyFunctional, c::Real) = c * Π
-(Π::EnergyFunctional) = -1.0 * Π
-(a::EnergyFunctional, b::EnergyFunctional) = a + (-b)

function _energy_term(t::_EnergyIntegral, problems, states, mode)
    args = map(t.density.args) do a
        a isa _EnergyInput || return a
        u = length(states) == 1 ? only(states) : states[_nl_index(problems, a.model)]
        a.op(u)
    end
    term = _NonlinearTerm(nothing, _NonlinearResponse(t.density.fun, args))
    return _assemble_nonlinear_term(term, t.domain, t.weight, t.gauss, t.workers, t.cache, mode)
end

function _check_energy_states(problems, states)
    length(states) == length(problems) ||
        throw(ArgumentError("Expected $(length(problems)) nodal fields in order of first appearance."))
    for (i, (P, u)) in enumerate(zip(problems, states))
        u isa _NonlinearField && u.model === P ||
            throw(ArgumentError("State $i must belong to field $(P.field). Check the order of the fields."))
        isNodal(u) && u.nsteps == 1 && size(u.a) == (ndofs(P), 1) ||
            throw(ArgumentError("State $i must be a single-step nodal field."))
    end
end

function _energy_add_block(A, B)
    # A dead load has a zero Hessian. Avoid copying a large stiffness matrix.
    (A === nothing || nnz(A) == 0) && return B
    return nnz(B) == 0 ? A : A + B
end

function _evaluate_energy(Π, states, mode)
    problems = Π.problems
    _check_energy_states(problems, states)
    mode !== :energy && Base.get_extension(@__MODULE__, :LowLevelFEMForwardDiffExt) === nothing &&
        error("Energy variations require ForwardDiff. Load it with `using ForwardDiff`.")
    n = length(problems)
    energy = 0.0
    want_r = mode !== :energy && mode !== :tangent
    want_K = mode !== :energy && mode !== :residual
    rs = want_r ? Vector{Union{Nothing,Vector{Float64}}}(nothing,n) : nothing
    ks = want_K ? Matrix{Union{Nothing,SparseMatrixCSC{Float64,Int}}}(nothing,n,n) : nothing
    for t in Π.terms
        fields, _, residuals, blocks, value = _energy_term(t, problems, states, mode)
        energy += value
        mode === :energy && continue
        for (i, P) in enumerate(fields)
            a = _nl_index(problems, P)
            if want_r
                if rs[a] === nothing
                    rs[a] = residuals[i]
                else
                    rs[a] .+= residuals[i]
                end
            end
            want_K || continue
            for (j, Q) in enumerate(fields)
                b = _nl_index(problems, Q)
                ks[a,b] = _energy_add_block(ks[a,b], blocks[i,j])
            end
        end
    end
    mode === :energy && return energy
    if want_r
        fields = map(eachindex(problems)) do i
            u = states[i]
            typeof(u)([], reshape(rs[i], :, 1), [0], [], 1, u.type, u.model)
        end
        r = n == 1 ? only(fields) : SystemVector(fields)
        mode === :residual && return r
    end
    if want_K
        K = if n == 1
            SystemMatrix(only(ks), only(problems))
        else
            blocks = Matrix{SystemMatrix}(undef, n, n)
            for (i, P) in enumerate(problems), (j, Q) in enumerate(problems)
                A = ks[i,j]
                blocks[i,j] = SystemMatrix(A === nothing ? spzeros(ndofs(P), ndofs(Q)) : A, Q, P)
            end
            SystemMatrix(blocks)
        end
        mode === :tangent && return K
    end
    mode === :both && return r, K
    return energy, r, K
end

(Π::EnergyFunctional)(states::_NonlinearField...) = _evaluate_energy(Π, states, :energy)

struct _Variation{M,F}
    functional::F
end
(v::_Variation{M})(states::_NonlinearField...) where M = _evaluate_energy(v.functional, states, M)

"""Return the first variation. `δ(Π)(u)` assembles the nodal residual using gradient AD."""
δ(Π::EnergyFunctional) = _Variation{:residual,typeof(Π)}(Π)

"""Return the second variation. `δ2(Π)(u)` assembles only the tangent system matrix."""
δ2(Π::EnergyFunctional) = _Variation{:tangent,typeof(Π)}(Π)
const δ² = δ2
δ(v::_Variation{:residual}) = δ2(v.functional)

"""Return the joint variation operator. `δ_δ2(Π)(u)` assembles `(r, K)` together."""
δ_δ2(Π::EnergyFunctional) = _Variation{:both,typeof(Π)}(Π)

"""Evaluate `(energy, r, K)` in one quadrature pass per integral using the same AD result."""
variations(Π::EnergyFunctional, states::_NonlinearField...) = _evaluate_energy(Π, states, :all)

_energy_zero(problems) = Tuple(_nl_field(P, zeros(ndofs(P)), IdDict()) for P in problems)

"""
    solveField(Π::EnergyFunctional; linear=Π.quadratic, support, kwargs...)
    solveField(Π::EnergyFunctional; nonlinear=true, initial=nothing, work=nothing, kwargs...)

Find a stationary point of an at most quadratic potential by solving
`K*u = -δ(Π)(0)` once. Declare each integral with `quadratic=true` or pass
`linear=true` here to assert that the total potential is at most quadratic.
Do not use this assertion for a nonlinear problem.

With `nonlinear=true`, use Newton iterations starting from a nodal field or
tuple of fields (zero by default). For proportional loading, pass the positive
external work `work=W` separately to solve `Π - λ*W`. Without `work`, `Π`
is the complete potential. See the callback method of `solveField` for load
stepping, line search and convergence options.

The energy and its derivatives use global components. The ordinary linear
solver handles prescribed values, MPCs, local coordinate systems, spectral
basis transformations and all other linear solver options.
"""
function solveField(Π::EnergyFunctional; linear::Union{Nothing,Bool}=nothing, nonlinear::Bool=false,
                    initial=nothing, work::Union{Nothing,EnergyFunctional}=nothing, kwargs...)
    if nonlinear
        linear === true && throw(ArgumentError("Choose either linear=true or nonlinear=true."))
        source = work === nothing ? Π : (λ -> Π - λ*work)
        problems = work === nothing ? Π.problems : _energy_problems(Π, work)
        states = initial === nothing ? _energy_zero(problems) : _newton_tuple(initial)
        _check_energy_states(problems, states)
        return _solve_newton(source, states; kwargs...)
    end
    initial === nothing && work === nothing ||
        throw(ArgumentError("Set nonlinear=true when using initial or work."))
    something(linear, Π.quadratic) || throw(ArgumentError(
        "The linear solver requires an at most quadratic potential. " *
        "If this holds, pass linear=true or declare each integral with quadratic=true."))
    u0 = _energy_zero(Π.problems)
    r, K = δ_δ2(Π)(u0...)
    r.a .*= -1
    return solveField(K, Global(r); kwargs...)
end
