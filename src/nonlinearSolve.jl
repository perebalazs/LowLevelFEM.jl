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
    else
        K = SystemMatrix(A, nothing, nothing, problems, offsets)
        Q = _build_multifield_coordinate_transformation(K, coordSys)
        T, R, prunable, protected = _multifield_mpc_transformation(K, mpc)
    end
    return (; problems, offsets, K, Q, T, R, mpc, prunable, protected)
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
    return (; L, R, free, prescribed, values)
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

function _newton_evaluate(assemble, x, layout, space)
    all(isfinite, x) || return nothing
    state = split_multifield_solution(x, layout.problems, layout.offsets, [0.0])
    result = try
        assemble(_newton_tuple(state)...)
    catch e
        _newton_invalid(e) || rethrow()
        return nothing
    end
    result isa Tuple && length(result) == 2 ||
        throw(ArgumentError("A nonlinear assembly callback must return (residual, tangent)."))
    r, K = result
    K isa SystemMatrix && r isa Union{_NonlinearField,SystemVector} ||
        throw(ArgumentError("Expected a nodal residual or SystemVector and a SystemMatrix."))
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
    residual = norm(view(b, space.free, 1))
    isfinite(residual) || return nothing
    return (; state, K, b, residual)
end

function _newton_direction(point, layout, space, options)
    Kr = _project_system_matrix(point.K.A, space.L)
    free = space.free
    if !isempty(layout.prunable)
        free = _remove_inactive_mpc_dofs(Kr, point.b, free, space.prescribed,
                                         layout.protected, layout.prunable)
    end
    system = (A=Kr[free,free], B=-point.b[free,:])
    dx = _solve_prepared_system(point.K, system; options...)
    dy = zeros(size(space.L, 2), 1)
    dy[free, :] .= dx
    return space.L * dy
end

function _newton_step(assemble, start, layout, space, controls, options)
    (; rtol, atol, maxiter, line_search, max_backtracks) = controls
    x = _newton_start(start, layout, space)
    point = _newton_evaluate(assemble, x, layout, space)
    initial = point === nothing ? Inf : point.residual
    tolerance = point === nothing ? Float64(atol) : max(atol, rtol*initial)
    residuals = [initial]
    backtracks = 0
    iterations = 0
    report(status) = (; status, iterations, backtracks, initial, residuals,
                        residual=point === nothing ? Inf : point.residual, tolerance)
    point === nothing && return nothing, report(:invalid_state)
    while point.residual > tolerance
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
            candidate = _newton_evaluate(assemble, trial, layout, space)
            # Residual merit also applies to a saddle point. Retain the
            # accepted tangent for the next correction without reassembly.
            if candidate !== nothing && (!line_search ||
                    candidate.residual <= max(tolerance, (1 - 1e-4*α)*point.residual))
                x, point = trial, candidate
                push!(residuals, point.residual)
                break
            end
            if !line_search || j == max_backtracks
                return nothing, report(candidate === nothing ? :invalid_state : :line_search_failed)
            end
            α *= 0.5
            backtracks += 1
        end
    end
    return (; x, state=point.state), report(:converged)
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

function _solve_newton(source, states; support=BoundaryCondition[], mpc=MPC[],
                       coordSys=CoordinateSystem[], steps::Int=1, adaptive::Bool=true,
                       min_step::Real=1e-6, max_steps::Int=1000,
                       rtol::Real=1e-8, atol::Real=1e-10, maxiter::Int=25,
                       line_search::Bool=true, max_backtracks::Int=12,
                       return_info::Bool=false, verbose::Bool=false,
                       solver=:auto, preconditioner=:auto, solveroptions=(;),
                       preconditioneroptions=(;))
    steps > 0 && max_steps >= steps ||
        throw(ArgumentError("Require 1 ≤ steps ≤ max_steps."))
    0 < min_step <= 1/steps ||
        throw(ArgumentError("Require 0 < min_step ≤ 1/steps."))
    maxiter > 0 && max_backtracks >= 0 ||
        throw(ArgumentError("Require maxiter > 0 and max_backtracks ≥ 0."))
    isfinite(rtol) && 0 <= rtol < 1 && isfinite(atol) && atol >= 0 ||
        throw(ArgumentError("Require 0 ≤ rtol < 1 and finite atol ≥ 0."))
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
    controls = (; rtol, atol, maxiter, line_search, max_backtracks)
    options = (; solver, preconditioner, solveroptions, preconditioneroptions)
    history = NamedTuple[]
    x = reduce(vcat, (u.a for u in states))
    λ = 0.0
    step = 1.0/steps
    while λ < 1.0
        length(history) < max_steps || throw(NonlinearConvergenceError(history, :step_limit))
        target = adaptive ? λ + step : (length(history) + 1)/steps
        target >= 1 - 8eps() && (target = 1.0)
        target > λ || throw(NonlinearConvergenceError(history, :step_underflow))
        space = fixed_space === nothing ? _newton_space(layout, support(target)) : fixed_space
        assemble = _newton_assembly(source, target)
        result, report = _newton_step(assemble, x, layout, space, controls, options)
        push!(history, (; load=target, increment=target-λ, report...))
        verbose && @info "Newton load step" history[end]...
        if result === nothing
            adaptive && path || throw(NonlinearConvergenceError(history, :no_cutback))
            step = (target - λ)/2
            step >= min_step || throw(NonlinearConvergenceError(history, :minimum_step))
            continue
        end
        # Commit only a converged state. Failed attempts never change x or λ.
        x, λ = result.x, target
        if λ == 1.0
            return return_info ? (; solution=result.state, history, residual=report.residual,
                                    iterations=sum(h.iterations for h in history)) : result.state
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
               steps=1, adaptive=true, min_step=1e-6, max_steps=1000,
               rtol=1e-8, atol=1e-10, maxiter=25, line_search=true,
               max_backtracks=12, return_info=false, verbose=false, kwargs...)

Solve stationary equations by Newton iteration. Supply either a function
`λ -> Π` returning the complete load-dependent energy or a function
`(λ, u, ...) -> (r, K)` assembling a residual and its consistent tangent in
global nodal coordinates. The latter can use the nonlinear weak-form DSL.
Callbacks must be side-effect free because trial states may be rejected.

`initial` is one nodal field or a tuple in system order. The returned solution
has the same field order. A fixed support is imposed in full at every step.
Use `support=λ -> [...]` to prescribe a displacement history. The usual
`mpc`, `coordSys`, `solver`, `preconditioner`, `solveroptions` and
`preconditioneroptions` keywords apply.

Load factors advance from 0 to 1 with initial increment `1/steps`.
With adaptation, failed attempts restart at the last accepted state with
half the increment. Easy steps allow growth by 1.5. Set `adaptive=false`
for equal increments. The line search halves the correction until the
projected residual norm decreases sufficiently. Convergence requires
`norm(r_free) ≤ max(atol, rtol*norm(r_free_initial))` at each step.
The free components are taken after rotation, approximation and MPC projection.

With `return_info=true` the result contains `solution`, `history`, the final
`residual`, and the total `iterations` including retries. History includes
each attempted load, increment, iteration and backtrack counts, initial and
final residual norms, the sequence `residuals` of accepted iterates,
tolerance and status. Failure throws
[`NonlinearConvergenceError`](@ref) with the attempt history.
"""
function solveField(source::Function; initial, nonlinear::Bool=false, kwargs...)
    nonlinear || throw(ArgumentError("Set nonlinear=true for a load-dependent functional or assembly callback."))
    return _solve_newton(source, _newton_tuple(initial); kwargs...)
end
