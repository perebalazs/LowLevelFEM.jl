# Stationary equations in the constrained space. All input/output fields are
# global nodal fields, including when the solver coordinates are spectral.
export NonlinearConvergenceError

"""Newton failure with the load factor, residual and history of attempted load steps."""
struct NonlinearConvergenceError <: Exception
    history::Vector{NamedTuple}
    reason::Symbol
end

function Base.showerror(io::IO, err::NonlinearConvergenceError)
    h = last(err.history)
    if err.reason == :step_limit
        return print(io, "Newton load stepping exhausted $(length(err.history)) attempts ",
                     "at λ=$(h.load) ($(h.status)). Review the history or increase max_steps.")
    end
    print(io, "Newton solve failed at λ=$(h.load) after $(h.iterations) iterations ",
          "($(h.status), free residual=$(h.residual), $(err.reason)). ",
          "Check the initial state, constraints and tangent, or reduce the load increment.")
end

_newton_tuple(u::_NonlinearField) = (u,)
_newton_tuple(u::Tuple) = u
_newton_tuple(u) = throw(ArgumentError("Supply a nodal field or a tuple of nodal fields as initial."))

# Build the same restriction and prolongation used by solveField before the
# first material evaluation, so even that evaluation satisfies the constraints.
function _newton_layout(states, mpc, coordSys)
    problems = Problem[u.model for u in states]
    sizes = ndofs.(problems)
    offsets = cumsum(sizes) .- sizes
    A = spzeros(sum(sizes), sum(sizes))
    if length(problems) == 1
        P = only(problems)
        K = SystemMatrix(A, P)
        rotation = _build_coordinate_transformation(P, coordSys)
        Q = rotation === nothing ? nothing : rotation.T
        T, R = field_transformation(P, mpc)
        prunable, protected = Int[], Int[]
        block_sizes = [size(T, 2)]
    else
        K = SystemMatrix(A, nothing, nothing, problems, offsets)
        Q = _build_multifield_coordinate_transformation(K, coordSys)
        block_sizes = Int[]
        T, R, prunable, protected = _multifield_mpc_transformation(K, mpc; block_sizes)
    end
    return (; problems, offsets, K, Q, T, R, mpc, prunable, protected, block_sizes)
end

function _newton_space(layout, support)
    (; K, Q, T, R, mpc) = layout
    if K.problems === nothing
        P = K.model
        fixed = constrainedDoFs(P, support)
        xD = applyBoundaryConditions(P, support; steps=1).a
        fixed, xD = singlefield_mpc_bc_data_matrix(P, mpc, fixed, xD)
    else
        _, fixed, xD = multifield_bc_data(K, support)
        fixed, xD = _multifield_mpc_bc_data(K, mpc, fixed, xD)
    end
    T, R, rows = _solver_dirichlet_basis(K, T, R, fixed)
    free, prescribed, values = reduced_bc_data_matrix(R, fixed, xD)
    _sem_check_dirichlet(T, prescribed, view(values, prescribed, :), rows, view(xD, rows, :))
    L = Q === nothing ? T : Q*T
    # Reduced block boundaries differ from the original nodal offsets.
    # The spectral Dirichlet basis changes coordinates within each block.
    ends = cumsum(layout.block_sizes)
    groups = map(eachindex(ends)) do i
        lo = i == 1 ? 0 : searchsortedlast(free, ends[i-1])
        view(free, lo+1:searchsortedlast(free, ends[i]))
    end
    return (; L, R, free, prescribed, values, groups)
end

function _newton_start(x, layout, space)
    local_x = layout.Q === nothing ? x : layout.Q' * x
    y = space.R * local_x
    y[space.prescribed] .= view(space.values, space.prescribed, 1)
    return space.L * y
end

# Domain errors (e.g. log(J) at J <= 0) may originate on assembly workers.
# Only numerical failures are recoverable. Never hide a user programming error.
_newton_invalid(e) = e isa Union{DomainError,SingularException}
_newton_invalid(e::TaskFailedException) = _newton_invalid(e.task.result)
_newton_invalid(e::CompositeException) = !isempty(e.exceptions) && all(_newton_invalid, e.exceptions)

# Copy solution data but preserve field descriptors, including SEM metadata.
_newton_copy_state(x) = deepcopy(x)
_newton_copy_state(x::AbstractField) = copy(x)
_newton_copy_state(x::Union{Tuple,NamedTuple}) = map(_newton_copy_state, x)
_newton_copy_state(x::Array{<:Number}) = copy(x)

struct _StatefulAssembly{F,S,C}
    source::F
    load::Float64
    committed::S
    copy_state::C
end

function (a::_StatefulAssembly)(fields...)
    # Every candidate, including a backtrack, starts from the same history.
    return a.source(a.load, fields..., a.copy_state(a.committed))
end

function _newton_parameters(x, n, name)
    x isa Real && return fill(Float64(x), n)
    x isa Union{Tuple,AbstractVector} && length(x) == n && all(y -> y isa Real, x) ||
        throw(ArgumentError("Supply $name as a number or one number per field ($n expected)."))
    return Float64[x...]
end

function _newton_scaling(scaling, rtol, atol, n)
    if scaling === :none
        rtol isa Real && atol isa Real ||
            throw(ArgumentError("Use scaling=:auto or field scales for per-field tolerances."))
        isfinite(rtol) && 0 <= rtol < 1 && isfinite(atol) && atol >= 0 ||
            throw(ArgumentError("Require 0 ≤ rtol < 1 and finite atol ≥ 0."))
        return nothing
    end
    scales = scaling === :auto ? zeros(n) : _newton_parameters(scaling, n, "scaling")
    scaling === :auto || all(x -> isfinite(x) && x > 0, scales) ||
        throw(ArgumentError("Use scaling=:none, :auto, or finite positive reference scales."))
    rel = _newton_parameters(rtol, n, "rtol")
    absolute = _newton_parameters(atol, n, "atol")
    all(x -> 0 <= x < 1, rel) && all(x -> isfinite(x) && x >= 0, absolute) ||
        throw(ArgumentError("Require 0 ≤ rtol < 1 and finite atol ≥ 0 for each field."))
    return (; scales, rel, absolute)
end

# Freeze thresholds for the entire attempt, including the line search.
function _newton_limits(point, scaling)
    scaling === nothing && return nothing
    reference = max.(scaling.scales, point.norms)
    return max.(scaling.absolute, scaling.rel .* reference)
end

function _newton_merit(point, limits)
    point === nothing && return Inf
    limits === nothing && return point.residual
    # A zero threshold requires an exactly zero block, including empty blocks.
    return maximum(eachindex(limits)) do i
        v = point.norms[i]
        iszero(v) ? 0.0 : v / limits[i]
    end
end

function _newton_evaluate(assemble, x, layout, space, scaling)
    all(isfinite, x) || return nothing
    solution = split_multifield_solution(x, layout.problems, layout.offsets, [0.0])
    result = try
        assemble(_newton_tuple(solution)...)
    catch e
        _newton_invalid(e) || rethrow()
        return nothing
    end
    if assemble isa _StatefulAssembly
        result isa Tuple && length(result) == 3 ||
            throw(ArgumentError("With state, return (residual, tangent, trial_state)."))
        r, tangent, trial_state = result
    else
        result isa Tuple && length(result) == 2 ||
            throw(ArgumentError("A nonlinear assembly callback must return (residual, tangent)."))
        r, tangent = result
        trial_state = nothing
    end
    tangent isa Union{SystemMatrix,SymmetricSystemMatrix} && r isa Union{_NonlinearField,SystemVector} ||
        throw(ArgumentError("Expected a nodal residual or SystemVector and a SystemMatrix."))
    K = parent_system(tangent)
    if layout.K.problems === nothing
        P = layout.K.model
        r.model === P && K.model === P && K.test_model === P ||
            throw(ArgumentError("Residual and tangent must match the initial field."))
    else
        r isa SystemVector && r.problems == K.problems == layout.problems &&
            r.offsets == K.offsets == layout.offsets ||
            throw(ArgumentError("Residual and tangent block order must match initial."))
    end
    size(r.a) == size(x) && size(K.A) == size(layout.K.A) ||
        throw(DimensionMismatch("The nonlinear residual or tangent has the wrong size."))
    all(isfinite, r.a) && all(isfinite, nonzeros(K.A)) || return nothing
    b = space.L' * r.a
    norms = scaling === nothing ? nothing : [norm(view(b, dofs, 1)) for dofs in space.groups]
    residual = norms === nothing ? norm(view(b, space.free, 1)) : norm(norms)
    isfinite(residual) || return nothing
    return (; solution, trial_state, K=tangent, b, residual, norms)
end

function _newton_direction(point, layout, space, options)
    Kr = _project_system_matrix(system_matrix_data(point.K), space.L)
    free = space.free
    if !isempty(layout.prunable)
        free = _remove_inactive_mpc_dofs(Kr, point.b, free, space.prescribed,
                                         layout.protected, layout.prunable)
    end
    system = (A=reduced_matrix_wrapper(point.K, Kr[free,free]), B=-point.b[free,:])
    dx = _solve_prepared_system(point.K, system; options...)
    dy = zeros(size(space.L, 2), 1)
    dy[free, :] .= dx
    return space.L * dy
end

function _newton_step(assemble, start, layout, space, controls, options)
    (; rtol, atol, maxiter, line_search, max_backtracks, scaling) = controls
    x = _newton_start(start, layout, space)
    point = _newton_evaluate(assemble, x, layout, space, scaling)
    limits = point === nothing ? nothing : _newton_limits(point, scaling)
    initial = merit = _newton_merit(point, limits)
    tolerance = scaling !== nothing ? 1.0 : point === nothing ? Float64(atol) : max(atol, rtol*initial)
    residuals = [initial]
    backtracks = 0
    iterations = 0
    report(status) = (; status, iterations, backtracks, initial, residuals,
                        residual=merit, tolerance, block_tolerances=limits,
                        block_residuals=point === nothing ? nothing : point.norms)
    point === nothing && return nothing, report(:invalid_state)
    while merit > tolerance
        iterations == maxiter && return nothing, report(:iteration_limit)
        dx = try
            _newton_direction(point, layout, space, options)
        catch e
            e isa Union{SingularException,PosDefException,LinearSolveConvergenceError} || rethrow()
            return nothing, report(:linear_solve_failed)
        end
        iterations += 1
        α = 1.0
        for j in 0:max_backtracks
            trial = x .+ α .* dx
            candidate = _newton_evaluate(assemble, trial, layout, space, scaling)
            trial_merit = _newton_merit(candidate, limits)
            # Residual merit also applies to a saddle point. Retain the
            # accepted tangent for the next correction without reassembly.
            if candidate !== nothing && (!line_search ||
                    trial_merit <= max(tolerance, (1 - 1e-4*α)*merit))
                x, point, merit = trial, candidate, trial_merit
                push!(residuals, merit)
                break
            end
            if !line_search || j == max_backtracks
                return nothing, report(candidate === nothing ? :invalid_state : :line_search_failed)
            end
            α *= 0.5
            backtracks += 1
        end
    end
    return (; x, solution=point.solution, state=point.trial_state), report(:converged)
end

# Construct the load-dependent potential only once per attempted step.
_newton_assembly(Π::EnergyFunctional, λ) = δ_δ2(Π)
function _newton_assembly(source::Function, λ)
    if applicable(source, λ)
        Π = source(λ)
        Π isa EnergyFunctional ||
            throw(ArgumentError("A function of λ alone must return an EnergyFunctional."))
        return δ_δ2(Π)
    end
    return (states...) -> source(λ, states...)
end

# Stack one field at a time to avoid an extra full block matrix for long paths.
function _newton_saved_solution(snapshots, loads, layout)
    fields = map(eachindex(layout.problems)) do i
        P = layout.problems[i]
        rows = layout.offsets[i] .+ (1:ndofs(P))
        _transient_field(P, stack(x -> view(x, rows, 1), snapshots), loads)
    end
    return length(fields) == 1 ? only(fields) : tuple(fields...)
end

function _solve_newton(source, states; support=BoundaryCondition[], mpc=MPC[],
                       coordSys=CoordinateSystem[], steps::Int=1, adaptive::Bool=true,
                       save_every=nothing,
                       min_step::Real=1e-6, max_steps::Int=1000,
                       scaling=:none, rtol=1e-8, atol=1e-10, maxiter::Int=25,
                       state=nothing, state_copy=_newton_copy_state,
                       line_search::Bool=true, max_backtracks::Int=12,
                       return_info::Bool=false, verbose::Bool=false,
                       solver=:auto, preconditioner=:auto, solveroptions=(;),
                       preconditioneroptions=(;))
    steps > 0 && max_steps >= steps ||
        throw(ArgumentError("Require 1 ≤ steps ≤ max_steps."))
    save_every === nothing || (save_every isa Integer && !(save_every isa Bool) && save_every > 0) ||
        throw(ArgumentError("save_every must be a positive integer or nothing."))
    0 < min_step <= 1/steps ||
        throw(ArgumentError("Require 0 < min_step ≤ 1/steps."))
    maxiter > 0 && max_backtracks >= 0 ||
        throw(ArgumentError("Require maxiter > 0 and max_backtracks ≥ 0."))
    stateful = state !== nothing
    stateful && !(source isa Function && applicable(source, 1.0, states..., state)) &&
        throw(ArgumentError("Use an assembly callback (λ, fields..., state) for history-dependent problems."))
    scaling = _newton_scaling(scaling, rtol, atol, length(states))
    isempty(states) && throw(ArgumentError("Provide at least one initial field."))
    all(u -> u isa _NonlinearField, states) || throw(ArgumentError("Expected initial nodal fields."))
    problems = Problem[]
    for u in states
        _nl_push_problem!(problems, u.model)
    end
    _check_energy_states(problems, states)
    path = source isa Function || support isa Function
    !path && steps > 1 && throw(ArgumentError(
        "Load stepping requires work=W, a function of λ, or load-dependent support."))
    layout = _newton_layout(states, mpc, coordSys)
    fixed_space = support isa Function ? nothing : _newton_space(layout, support)
    controls = (; rtol, atol, maxiter, line_search, max_backtracks, scaling)
    options = (; solver, preconditioner, solveroptions, preconditioneroptions)
    history = NamedTuple[]
    snapshots = save_every === nothing ? nothing : Matrix{Float64}[]
    loads = save_every === nothing ? nothing : Float64[]
    accepted = 0
    x = reduce(vcat, (u.a for u in states))
    λ = 0.0
    step = 1.0/steps
    while λ < 1.0
        length(history) < max_steps || throw(NonlinearConvergenceError(history, :step_limit))
        target = adaptive ? λ + step : (length(history) + 1)/steps
        target >= 1 - 8eps() && (target = 1.0)
        target > λ || throw(NonlinearConvergenceError(history, :step_underflow))
        space = fixed_space === nothing ? _newton_space(layout, support(target)) : fixed_space
        assemble = stateful ? _StatefulAssembly(source, target, state, state_copy) :
                   _newton_assembly(source, target)
        # A user callback can call ∫ directly. Scope the hint to this task
        # and restore any enclosing solve's choice even if the callback throws.
        result, report = task_local_storage(_SharedLaw, steps > 1) do
            _newton_step(assemble, x, layout, space, controls, options)
        end
        push!(history, (; load=target, increment=target-λ, report...))
        verbose && @info "Newton load step" history[end]...
        if result === nothing
            adaptive && path || throw(NonlinearConvergenceError(history, :no_cutback))
            step = (target - λ)/2
            step >= min_step || throw(NonlinearConvergenceError(history, :minimum_step))
            continue
        end
        # Commit only a converged state. Failed attempts never change x or λ.
        x, λ, state = result.x, target, result.state
        accepted += 1
        if save_every !== nothing && (λ == 1.0 || accepted % save_every == 0)
            # Each new step starts from a fresh projection, leaving x intact.
            push!(snapshots, x)
            push!(loads, λ)
        end
        if λ == 1.0
            solution = save_every === nothing ? result.solution :
                       _newton_saved_solution(snapshots, loads, layout)
            if !return_info
                return stateful ? (solution, state) : solution
            end
            info = (; solution, history, residual=report.residual,
                      iterations=sum(h.iterations for h in history))
            return stateful ? (; info..., state) : info
        end
        if adaptive
            if report.iterations <= 4 && report.backtracks == 0
                step *= 1.5
            elseif report.iterations > 8 || report.backtracks > 3
                step = max(min_step, step/2)
            end
        end
    end
end

"""
    solveField(source::Function; nonlinear=true, initial, support=BoundaryCondition[],
               steps=1, adaptive=true, save_every=nothing, min_step=1e-6, max_steps=1000,
               scaling=:none, rtol=1e-8, atol=1e-10, maxiter=25, line_search=true,
               state=nothing, state_copy=LowLevelFEM._newton_copy_state,
               max_backtracks=12, return_info=false, verbose=false, kwargs...)

Solve stationary equations by Newton iteration. Supply either a function
`λ -> Π` returning the complete load-dependent energy or a function
`(λ, u, ...) -> (r, K)` assembling a residual and its consistent tangent in
global nodal coordinates. The latter can use the nonlinear weak-form DSL.
For a material with history, supply `state=state0` and define
`assemble(λ, u, ..., state)` returning `(r, K, trial_state)`. Each evaluation
starts from the last converged state, including rejected line search trials
and load retries. The default copies fields (sharing their model), numerical
arrays, tuples and named tuples, and uses `deepcopy` for other objects.
Use `state_copy=identity` only if the callback treats the committed state
as read-only and constructs fresh trial data. Custom copy functions must
isolate all mutable history. Side effects outside this state are not undone.
With history the return value is `(solution, state)`, including when the
solution itself is a tuple. With `return_info=true` use `info.state`.
The tangent may also be wrapped in `Symmetric` when appropriate.

`initial` is one nodal field or a tuple in system order. The returned solution
has the same field order. A fixed support is imposed in full at every step.
Use `support=λ -> [...]` to prescribe a displacement history. The usual
`mpc`, `coordSys`, `solver`, `preconditioner`, `solveroptions` and
`preconditioneroptions` keywords apply.

Load factors advance from 0 to 1 with initial increment `1/steps`.
With adaptation, failed attempts restart at the last accepted state with
half the increment. Easy steps allow growth by 1.5. Set `adaptive=false`
for equal increments. The line search halves the correction until the
projected residual norm decreases sufficiently. With `scaling=:none` convergence requires
`norm(r_free) ≤ max(atol, rtol*norm(r_free_initial))` at each step.
The free components are taken after rotation, approximation and MPC projection.

By default, return only the final solution. With `save_every=k` (a positive
integer), store every k-th converged load step and always the final step once.
The initial guess, rejected attempts and intermediate iterations are excluded.
Each returned field has one column per saved step and the corresponding load
factors in `.t` for [`showDoFResults`](@ref). For exactly 20 frames use
`steps=20, adaptive=false, save_every=1`. Material state remains final-only.

Use `scaling=:auto` to check each field separately, or give positive
reference floors in field order, e.g. `scaling=(1e3,1e-4)`. For field `i`
the threshold is `max(atolᵢ, rtolᵢ * max(norm(rᵢ_initial), floorᵢ))`.
Automatic scaling sets the floors to zero. Both tolerances can be scalars
or tuples in scaled mode. Keep `atolᵢ` positive for initially balanced
fields unless you provide a positive reference floor. A zero threshold
requires an exactly zero block. Convergence and line search use the maximum
ratio of field norm to threshold, with convergence at a ratio of at most 1.
The block thresholds remain fixed during each attempted increment.
The linear system itself is unchanged.

With `return_info=true` the result contains `solution`, `history`, the final
`residual`, and the total `iterations` including retries. History includes
each attempted load, increment, iteration and backtrack counts, initial and
final residual norms, the sequence `residuals` of accepted iterates,
tolerance and status. With scaling, `residual` and `residuals` are normalized
ratios. Each attempt reports final unscaled `block_residuals` alongside
`block_tolerances` when available. Failure throws
[`NonlinearConvergenceError`](@ref) with the attempt history.
"""
function solveField(source::Function; initial, nonlinear::Bool=false, kwargs...)
    nonlinear || throw(ArgumentError("Set nonlinear=true for a load-dependent functional or assembly callback."))
    return _solve_newton(source, _newton_tuple(initial); kwargs...)
end
