###############################################################################
#                                                                             #
#                              solve.jl                                       #
#                                                                             #
#  Linear finite-element solution pipeline.                                  #
#                                                                             #
#      prepare  ->  solve_linear_system  ->  reconstruct                      #
#                                                                             #
#  Supports single-field and multifield systems, reduced-order interpolation, #
#  MPCs, local coordinate systems, multiple right-hand sides, and direct or   #
#  iterative linear solvers.                                                 #
#                                                                             #
###############################################################################

using LinearAlgebra
using SparseArrays

export Global, solveField, rotateResult, LinearSolveConvergenceError

const _SolveFieldType = Union{ScalarField,VectorField,TensorField}

"""
    GlobalField{F}

Internal wrapper marking right-hand-side data as expressed in the global
Cartesian coordinate system. Construct it through [`Global`](@ref).
"""
struct GlobalField{F}
    field::F
end

"""
    SolveRHS{F}

Internal symbolic sum of right-hand-side data expressed partly in local solver
coordinates and partly in global Cartesian coordinates.
"""
struct SolveRHS{F}
    local_part::Union{Nothing,F}
    global_part::Union{Nothing,F}
end

"""
    Global(f)

Mark right-hand-side data as expressed in the global Cartesian coordinate
system.

When `coordSys` is supplied to [`solveField`](@ref), ordinary unwrapped loads
are interpreted directly in the local solver components. `Global(f)` is the
explicit exception: its Cartesian components are transformed to the local
solver basis before the linear system is solved.

`Global` accepts scalar, vector and tensor fields as well as multifield
`SystemVector`s. It can also be combined with local load terms, for example

## Example

```julia
f = f_local + Global(f_gravity)
```

```julia
e1 = VectorField(U, "right", [0.0, 1.0, 0.0])
cs = CoordinateSystem(e1)

u = solveField(
    K,
    Global(f);
    support=support,
    coordSys=[cs]
)
```
"""
Global(f::_SolveFieldType) = GlobalField(f)
Global(F::SystemVector) = GlobalField(F)

# =============================================================================
# RHS expression handling
# =============================================================================

function _check_rhs_compatibility(
    a::SystemVector,
    b::SystemVector
)
    a.problems == b.problems ||
        error("solveField: multifield RHS Problem ordering mismatch.")

    a.offsets == b.offsets ||
        error("solveField: multifield RHS offsets are incompatible.")

    size(a.a) == size(b.a) ||
        error("solveField: multifield RHS vectors have incompatible sizes.")

    return nothing
end

function _merge_rhs_fields(
    a::SystemVector,
    b::SystemVector
)
    _check_rhs_compatibility(a, b)

    return SystemVector(
        a.a + b.a,
        a.model,
        a.problems,
        a.offsets
    )
end

function _check_rhs_compatibility(a, b)
    typeof(a) === typeof(b) ||
        error("solveField: local and global load terms must have the same field type.")

    a.model === b.model ||
        error("solveField: local and global load terms must belong to the same Problem.")

    size(a.a) == size(b.a) ||
        error("solveField: local and global load terms have incompatible sizes.")

    return nothing
end

_merge_rhs_fields(::Nothing, b) = b
_merge_rhs_fields(a, ::Nothing) = a

function _merge_rhs_fields(a, b)
    _check_rhs_compatibility(a, b)
    return a + b
end

function Base.:+(a::_SolveFieldType, b::GlobalField)
    _check_rhs_compatibility(a, b.field)
    return SolveRHS(a, b.field)
end

Base.:+(a::GlobalField, b::_SolveFieldType) = b + a

function Base.:+(a::GlobalField, b::GlobalField)
    _check_rhs_compatibility(a.field, b.field)
    return SolveRHS(nothing, a.field + b.field)
end

function Base.:+(
    a::SystemVector,
    b::GlobalField{<:SystemVector}
)
    _check_rhs_compatibility(a, b.field)
    return SolveRHS(a, b.field)
end

Base.:+(
    a::GlobalField{<:SystemVector},
    b::SystemVector
) = b + a

function Base.:+(
    a::GlobalField{<:SystemVector},
    b::GlobalField{<:SystemVector}
)
    return SolveRHS(
        nothing,
        _merge_rhs_fields(a.field, b.field)
    )
end

function Base.:+(
    a::SolveRHS{SystemVector},
    b::SystemVector
)
    return SolveRHS(
        _merge_rhs_fields(a.local_part, b),
        a.global_part
    )
end

Base.:+(
    a::SystemVector,
    b::SolveRHS{SystemVector}
) = b + a

function Base.:+(a::SolveRHS, b::_SolveFieldType)
    return SolveRHS(
        _merge_rhs_fields(a.local_part, b),
        a.global_part
    )
end

Base.:+(a::_SolveFieldType, b::SolveRHS) = b + a

function Base.:+(a::SolveRHS, b::GlobalField)
    return SolveRHS(
        a.local_part,
        _merge_rhs_fields(a.global_part, b.field)
    )
end

Base.:+(a::GlobalField, b::SolveRHS) = b + a

function Base.:+(a::SolveRHS, b::SolveRHS)
    return SolveRHS(
        _merge_rhs_fields(a.local_part, b.local_part),
        _merge_rhs_fields(a.global_part, b.global_part)
    )
end

_rhs_parts(f::_SolveFieldType) = (f, nothing)
_rhs_parts(F::SystemVector) = (F, nothing)
_rhs_parts(f::GlobalField) = (nothing, f.field)
_rhs_parts(f::SolveRHS) = (f.local_part, f.global_part)

function _rhs_template(rhs)
    local_part, global_part = _rhs_parts(rhs)

    if local_part !== nothing
        return local_part
    elseif global_part !== nothing
        return global_part
    else
        error("solveField: empty right-hand side.")
    end
end


# =============================================================================
# Linear solver backend
# =============================================================================

const _ITERATIVE_SOLVERS = (:cg, :gmres)
const _PRECONDITIONERS = (:auto, :none, :ich, :ilu)

"""
    LinearSolveConvergenceError

An iterative linear solver stopped before convergence. The fields `solver`,
`iterations`, and `residual_norm` record the backend, completed iteration count,
and final true residual norm `norm(A*x-b)`.

By default `solveField`, HHT and FDM propagate this error rather than accepting
an unconverged linear solution. Set `solveroptions=(on_failure=:warn, ...)`
explicitly to warn and return the last iterate instead.
"""
struct LinearSolveConvergenceError{T<:Real} <: Exception
    solver::Symbol
    iterations::Int
    residual_norm::T
end

function Base.showerror(io::IO, err::LinearSolveConvergenceError)
    print(io, uppercase(string(err.solver)), " did not converge after ",
          err.iterations, " iterations; residual norm = ", err.residual_norm, ".")
end

function _require_iterative_solver(::Val{solver}) where solver
    error(
        "Solver :$solver requires IterativeSolvers.jl.\n" *
        "Install it with:\n" *
        "    ] add IterativeSolvers\n" *
        "and load it with:\n" *
        "    using IterativeSolvers"
    )
end

function _solve_iterative(
    ::Val{solver},
    A,
    b;
    preconditioner=nothing,
    solveroptions=(;)
) where solver
    error("Iterative solver :$solver is not available.")
end

function _build_preconditioner(
    ::Val{pc},
    A;
    preconditioneroptions=(;)
) where pc
    package =
        pc === :ich ? "Preconditioners" :
        pc === :ilu ? "IncompleteLU" :
        "the corresponding optional package"

    error(
        "Preconditioner :$pc requires $package.jl.\n" *
        "Install and load the package before selecting this preconditioner."
    )
end

"""
    solve_linear_system(
        A, B;
        solver=:backslash,
        preconditioner=:auto,
        solveroptions=(;),
        preconditioneroptions=(;)
    )

Solve `A * X = B` for one or multiple right-hand sides stored columnwise.

# Solvers

Supported solver symbols are `:backslash`, `:auto_symmetric`, `:lu`,
`:lu_no_ordering`, `:cholesky`, `:ldlt`, `:qr`, `:cg`, and `:gmres`.

`:auto_symmetric` first attempts a Cholesky factorization. If the matrix is not
positive definite, a warning is emitted and the system is solved with sparse
LU instead. Explicit `solver=:cholesky` does not fall back to LU.

The iterative solvers `:cg` and `:gmres` are provided through the optional
`IterativeSolvers.jl` extension.

# Preconditioning

With `preconditioner=:auto`, the default iterative combinations are

- `:cg` + `:ich` for matrices wrapped in `Symmetric` or `Hermitian`;
- `:gmres` + `:ilu`.

`:ich` is provided by the optional `Preconditioners.jl` extension and `:ilu`
by the optional `IncompleteLU.jl` extension. Use `preconditioner=:none` to
disable preconditioning explicitly. A preconstructed preconditioner object may
also be passed directly through `preconditioner`.

`solveroptions` is a `NamedTuple` of native iterative-solver keyword options.
The LowLevelFEM option `on_failure` defaults to `:error`, raising
[`LinearSolveConvergenceError`](@ref) on nonconvergence. Set `on_failure=:warn`
to emit a warning and return the final iterate explicitly.
The keywords `log`, `Pl`, `Pr`, and `initially_zero` are managed internally by
LowLevelFEM and must not be supplied. `solveroptions` is rejected for direct
solvers rather than being ignored silently.

`preconditioneroptions` is a `NamedTuple` forwarded to the selected
preconditioner backend. It is only meaningful when LowLevelFEM constructs the
preconditioner from a symbolic choice such as `:ich` or `:ilu`; it is rejected
for `:none`, preconstructed preconditioners, and direct solvers.

For multiple right-hand sides, the factorization or preconditioner is
constructed once and reused for all columns of `B`. Transient solvers reuse
the same preparation across time steps through `prepare_linear_solver`.
"""
function solve_linear_system(A, B; kwargs...)
    prepared = prepare_linear_solver(A; kwargs...)
    return solve_prepared_linear_system(prepared, B)
end

struct _PreparedLinearSolver{TA,TF,TP,TO}
    A::TA
    factor::TF
    preconditioner::TP
    solver::Symbol
    solveroptions::TO
end

"""
    prepare_linear_solver(A; solver=:backslash, preconditioner=:auto,
                          solveroptions=(;), preconditioneroptions=(;))

Prepare a reusable linear solve. A direct factorization or iterative
preconditioner is constructed once for the fixed matrix `A`. The same backend
and option validation are used by `solveField`, HHT and FDM.
"""
function prepare_linear_solver(
    A;
    solver=:backslash,
    preconditioner=:auto,
    solveroptions=(;),
    preconditioneroptions=(;)
)
    _check_solveroptions(solveroptions)
    _check_preconditioneroptions(preconditioneroptions)

    if !(solver in _ITERATIVE_SOLVERS)
        isempty(solveroptions) ||
            error("solveroptions are only supported with iterative solvers.")

        isempty(preconditioneroptions) ||
            error("preconditioneroptions are only supported with iterative solvers.")

        if !(preconditioner isa Symbol && preconditioner in (:auto, :none))
            error("Preconditioners are only supported with iterative solvers.")
        end
    end

    F = nothing
    P = nothing
    if solver === :backslash
        # Diagonal sparse storage must not turn transient state vectors sparse.
        F = if size(A, 1) == size(A, 2) && isdiag(A)
            d = Vector(diag(A))
            bad = findfirst(x -> !isfinite(x) || iszero(x), d)
            bad === nothing || throw(SingularException(bad))
            Diagonal(d)
        else
            factorize(A)
        end

    elseif solver === :auto_symmetric
        try
            F = cholesky(A)
        catch err
            if err isa PosDefException
                @warn(
                    "Cholesky factorization failed because the symmetric system is not " *
                    "positive definite. Falling back to LU factorization."
                )
                F = lu(sparse(A))
            else
                rethrow()
            end
        end

    elseif solver === :lu
        A0 = A isa Union{Symmetric,Hermitian} ? sparse(A) : A
        F = lu(A0)

    elseif solver === :lu_no_ordering
        A0 = A isa Union{Symmetric,Hermitian} ? sparse(A) : A
        F = lu(A0, q=nothing)

    elseif solver === :cholesky
        F = cholesky(A)

    elseif solver === :ldlt
        A isa Union{Symmetric,Hermitian} ||
            error(
                "solver=:ldlt requires a symmetric system. " *
                "Use Symmetric(K) to mark the system as symmetric."
            )

        F = ldlt(A)

    elseif solver === :qr
        F = qr(A)

    elseif solver in _ITERATIVE_SOLVERS

        _require_iterative_solver(Val(solver))

        pc = _resolve_preconditioner(
            A,
            solver,
            preconditioner
        )

        if pc === :none
            isempty(preconditioneroptions) ||
                error(
                    "preconditioneroptions cannot be used with preconditioner=:none."
                )
            P = nothing

        elseif pc isa Symbol
            P = _build_preconditioner(
                Val(pc),
                A;
                preconditioneroptions=preconditioneroptions
            )

        else
            isempty(preconditioneroptions) ||
                error(
                    "preconditioneroptions cannot be used when a preconstructed " *
                    "preconditioner object is supplied."
                )
            P = pc
        end

    else
        error("Unknown linear solver: $solver. Hint: choose solver=:backslash, :lu, :lu_no_ordering, :cholesky, :ldlt, :qr, :cg or :gmres.")
    end
    return _PreparedLinearSolver(A, F, P, solver, solveroptions)
end

function solve_prepared_linear_system(prepared::_PreparedLinearSolver, B::AbstractVecOrMat)
    # UMFPACK cannot solve against SparseVector right-hand sides. Results of
    # a linear solve are dense even when input data happen to be sparse.
    rhs = B isa Union{SparseVector,SparseMatrixCSC} ? Array(B) : B
    if prepared.factor !== nothing
        return prepared.factor \ rhs
    end
    if rhs isa AbstractVector
        return _solve_iterative(Val(prepared.solver), prepared.A, rhs;
            preconditioner=prepared.preconditioner, solveroptions=prepared.solveroptions)
    end
    T = promote_type(float(eltype(prepared.A)), float(eltype(rhs)))
    X = Matrix{T}(undef, size(prepared.A, 2), size(rhs, 2))
    for j in axes(rhs, 2)
        X[:, j] = _solve_iterative(Val(prepared.solver), prepared.A, @view(rhs[:, j]);
            preconditioner=prepared.preconditioner, solveroptions=prepared.solveroptions)
    end
    return X
end

function _check_solveroptions(options)
    options isa NamedTuple ||
        error("solveroptions must be a NamedTuple. Hint: use solveroptions=(reltol=1e-8,) for an iterative solver; keep the trailing comma for a single option, or use (;) for defaults.")

    get(options, :on_failure, :error) in (:error, :warn) ||
        throw(ArgumentError("solveroptions.on_failure must be :error or :warn."))

    reserved = (:log, :Pl, :Pr, :initially_zero)

    for key in reserved
        key in keys(options) &&
            error(
                "Solver option `$key` is managed internally by the linear solver."
            )
    end

    return nothing
end

function _check_preconditioneroptions(options)
    options isa NamedTuple ||
        error("preconditioneroptions must be a NamedTuple. Hint: use (; option=value) with an option supported by the selected preconditioner, or (;) for defaults.")

    return nothing
end

"""
    default_solver(K)

Return the default linear solver associated with the matrix wrapper.
"""
default_solver(::SystemMatrix) = :backslash
default_solver(::SymmetricSystemMatrix) = :auto_symmetric


# =============================================================================
# Kinematic reduction and boundary-condition helpers
# =============================================================================

"""
    field_transformation(P, mpc=MPC[])

Return prolongation and restriction matrices containing the full solver-space
transformation of a single field. The intrinsic approximation transformation
(cached reduced-order or spectral basis mapping) is composed with any supported
multi-point constraints by the common multifield transformation backend.
"""
function field_transformation(
    P::Problem,
    mpc::Vector{MPC}=MPC[]
)
    return _singlefield_mpc_transformation(P, mpc)
end

"""
    singlefield_mpc_bc_data_matrix(P, mpc, fixed, xD)

Transfer prescribed values from MPC slave DOFs to their final master DOFs for
one or multiple right-hand sides.
"""
function singlefield_mpc_bc_data_matrix(
    P::Problem,
    mpc::Vector{MPC},
    fixed::Vector{Int},
    xD::AbstractMatrix
)
    isempty(mpc) && return fixed, xD

    nsteps = size(xD, 2)
    xD_eff = zeros(eltype(xD), size(xD))
    fixed_eff = Int[]

    for j in 1:nsteps
        fixed_j, xD_j = _singlefield_mpc_bc_data(
            P,
            mpc,
            fixed,
            @view xD[:, j]
        )

        if j == 1
            fixed_eff = fixed_j
        elseif fixed_j != fixed_eff
            error("MPC: inconsistent constrained DOFs between right-hand sides.")
        end

        xD_eff[:, j] .= xD_j
    end

    return fixed_eff, xD_eff
end

"""
    reduced_bc_data_matrix(R, fixed, xD)

Map full-space Dirichlet data with one or multiple right-hand sides to the
reduced space.
"""
function reduced_bc_data_matrix(
    R::SparseMatrixCSC,
    fixed::AbstractVector{<:Integer},
    xD::AbstractMatrix
)
    nr = size(R, 1)

    if isempty(fixed)
        return (
            collect(1:nr),
            Int[],
            zeros(eltype(xD), nr, size(xD, 2))
        )
    end

    free_r, fixed_r, _ = reduced_bc_data(
        R,
        fixed,
        @view xD[:, 1]
    )

    xD_r = R * xD

    return free_r, fixed_r, xD_r
end

# Whole-trace data normally use the intrinsic restriction directly. A
# pointwise spectral constraint can require a change of solver coordinates.
function _solver_dirichlet_basis(K::SystemMatrix, T, R, fixed)
    isempty(fixed) && return T, R, Int[]
    if K.problems === nothing
        K.model.basis === :spectral || return T, R, Int[]
        return _sem_dirichlet_basis(T, R, fixed, fixed)
    end
    spectral_fixed = Int[]
    for (P, offset) in zip(K.problems, K.offsets)
        P.basis === :spectral || continue
        append!(spectral_fixed, (i for i in fixed if offset < i <= offset+ndofs(P)))
    end
    return _sem_dirichlet_basis(T, R, fixed, spectral_fixed)
end

parent_system(K::SystemMatrix) = K
parent_system(K::SymmetricSystemMatrix) = K.parent

# A SymmetricSystemMatrix declares one authoritative triangle. Expand it before
# a change of basis; wrapping the projected raw triangle loses cross terms.
system_matrix_data(K::SystemMatrix) = K.A
system_matrix_data(K::SymmetricSystemMatrix) = sparse(Symmetric(K.parent.A, K.uplo))

function _project_system_matrix(A, T)
    if size(T, 1) == size(T, 2) && isdiag(T) && all(isone, diag(T))
        return A
    end
    if A isa SparseMatrixCSC{Float64,Int} && T isa SparseMatrixCSC{Float64,Int}
        n = size(T, 2)
        if size(A) == (n, n) && size(T, 1) == n && T.colptr == 1:(n + 1)
            p = @view rowvals(T)[1:n]
            if all(isone, @view nonzeros(T)[1:n]) && isperm(p)
                # T maps reduced column j to full-space row p[j].
                return A[p, p]
            end
        end
    end
    AT = A * T
    _shrink_csc!(AT)
    result = T' * AT
    return _shrink_csc!(result)
end

reduced_matrix_wrapper(::SystemMatrix, A) = A
reduced_matrix_wrapper(K::SymmetricSystemMatrix, A) = Symmetric(A, K.uplo)


# =============================================================================
# VectorField-based coordinate systems
# =============================================================================

function _coordinate_field_support_nodes(v::VectorField)
    P = v.model
    gmsh.model.setCurrent(P.name)

    if isElementwise(v)
        nodes = Int[]

        for elem in v.numElem
            _, nodeTags, _, _ = gmsh.model.mesh.getElement(elem)
            append!(nodes, Int.(nodeTags))
        end

        sort!(unique!(nodes))
        return nodes
    end

    ncomp = v.type == :v2D ? 2 : 3
    nodes = Int[]
    tol = 100 * eps(Float64)

    for node in 1:P.non
        i0 = (node - 1) * ncomp
        value = @view v.a[i0 + 1:i0 + ncomp, 1]
        norm(value) > tol && push!(nodes, node)
    end

    return nodes
end

function _coordinate_nodal_field(v::VectorField)
    v.nsteps == 1 ||
        error("CoordinateSystem: direction fields must contain exactly one step.")

    return isNodal(v) ? v : elementsToNodes(v)
end

function _coordinate_direction(
    vn::VectorField,
    node::Int,
    dim::Int
)
    isNodal(vn) ||
        error("CoordinateSystem: internal direction field must be nodal.")

    ncomp = vn.type == :v2D ? 2 : 3

    ncomp >= dim ||
        error("CoordinateSystem: direction field has too few components.")

    i0 = (node - 1) * ncomp
    return Vector{Float64}(vn.a[i0 + 1:i0 + dim, 1])
end

"""
    _coordinate_transformation(P, cs)

Build a nodal `Transformation` from a VectorField-based coordinate-system
definition. The returned matrix maps local nodal components to global nodal
components.
"""
function _coordinate_transformation(
    P::Problem,
    cs::CoordinateSystem
)
    P.pdim == P.dim ||
        error("CoordinateSystem requires a vector field with pdim == dim.")

    P.dim in (2, 3) ||
        error("CoordinateSystem currently supports only 2D and 3D vector fields.")

    cs.e1.model === P ||
        error("CoordinateSystem: e1 belongs to a different Problem.")

    if cs.e2 !== nothing
        cs.e2.model === P ||
            error("CoordinateSystem: e2 belongs to a different Problem.")
    end
    if cs.sig == 0
        error("Handedness of the coordinate system must be :right or :left")
    end

    nodes1 = _coordinate_field_support_nodes(cs.e1)
    isempty(nodes1) && error("CoordinateSystem: e1 has empty support.")

    e1n = _coordinate_nodal_field(cs.e1)
    e2n = nothing

    if cs.e2 !== nothing && P.dim == 2
        error("CoordinateSystem: in 2D only one direction must be given.")
    end

    if cs.e2 !== nothing
        nodes2 = _coordinate_field_support_nodes(cs.e2)
        nodes1 == nodes2 ||
            error("CoordinateSystem: e1 and e2 must have identical nodal support.")
        e2n = _coordinate_nodal_field(cs.e2)
    elseif P.dim == 3
        error("CoordinateSystem: a second direction field is required in 3D.")
    end

    nd = ndofs(P)
    active_dofs = falses(nd)

    for node in nodes1
        i0 = (node - 1) * P.dim
        active_dofs[i0 + 1:i0 + P.dim] .= true
    end

    I = Int[]
    J = Int[]
    V = Float64[]

    sizehint!(I, nd + length(nodes1) * P.dim^2)
    sizehint!(J, nd + length(nodes1) * P.dim^2)
    sizehint!(V, nd + length(nodes1) * P.dim^2)

    for dof in 1:nd
        if !active_dofs[dof]
            push!(I, dof)
            push!(J, dof)
            push!(V, 1.0)
        end
    end

    tol = sqrt(eps(Float64))

    for node in nodes1
        e1 = _coordinate_direction(e1n, node, P.dim)
        n1 = norm(e1)
        n1 > tol ||
            error("CoordinateSystem: zero first direction at node $node.")
        e1 ./= n1

        if P.dim == 2
            if cs.sig > 0
                e2 = [-e1[2], e1[1]]
            else
                e2 = [e1[2], -e1[1]]
            end

            #=
            if cs.e2 !== nothing
                e2ref = _coordinate_direction(e2n, node, P.dim)
                if norm(e2ref) > tol && dot(e2, e2ref) < 0 && cs.sig > 0
                    e2 .*= -1
                end
            end
            =#

            Qnode = hcat(e1, e2)
        else
            e2raw = _coordinate_direction(e2n, node, P.dim)
            e2 = e2raw - dot(e1, e2raw) * e1
            n2 = norm(e2)
            n2 > tol ||
                error("CoordinateSystem: first and second directions are parallel at node $node.")
            e2 ./= n2

            e3 = cs.sig > 0 ? cross(e1, e2) : cross(e2, e1)
            #e3 = cs.sig * cross(e1, e2)
            n3 = norm(e3)
            n3 > tol ||
                error("CoordinateSystem: degenerate local basis at node $node.")
            e3 ./= n3

            Qnode = hcat(e1, e2, e3)
        end

        i0 = (node - 1) * P.dim

        for j in 1:P.dim
            for i in 1:P.dim
                value = Qnode[i, j]
                if value != 0.0
                    push!(I, i0 + i)
                    push!(J, i0 + j)
                    push!(V, value)
                end
            end
        end
    end

    Q = sparse(I, J, V, nd, nd)
    dropzeros!(Q)

    return Transformation(Q, P.non, P.dim), nodes1
end

"""
    _build_coordinate_transformation(P, coordSys)

Build the combined nodal coordinate transformation. Coordinate systems must
have disjoint nodal support.
"""
function _build_coordinate_transformation(
    P::Problem,
    coordSys
)
    isempty(coordSys) && return nothing

    P.pdim == P.dim ||
        error("CoordinateSystem requires a vector field with pdim == dim.")

    Q = Transformation(
        spdiagm(0 => ones(Float64, ndofs(P))),
        P.non,
        P.dim
    )

    used_nodes = Set{Int}()

    for cs in coordSys
        cs isa CoordinateSystem ||
            error(
                "Coordinate systems must be created from VectorField " *
                "directions, e.g. CoordinateSystem(e1, e2)."
            )

        Qi, nodes = _coordinate_transformation(P, cs)
        overlap = intersect(used_nodes, Set(nodes))

        isempty(overlap) ||
            error(
                "Overlapping coordinate systems are not supported; " *
                "$(length(overlap)) node(s) are assigned more than once."
            )

        union!(used_nodes, nodes)
        Q = Q * Qi
    end

    return Q
end


# =============================================================================
# Result transformation to local coordinate systems
# =============================================================================

@inline function _result_coordinate_block(
    Q::Transformation,
    node::Int,
    dim::Int
)
    i0 = (node - 1) * dim
    dofs = i0 + 1:i0 + dim
    return Matrix(Q.T[dofs, dofs])
end

@inline function _result_tensor_basis(Qnode::AbstractMatrix, dim::Int)
    if dim == 3
        return Qnode
    elseif dim == 2
        Q3 = Matrix{Float64}(I, 3, 3)
        Q3[1:2, 1:2] .= Qnode
        return Q3
    end

    error("rotateResult: only 2D and 3D coordinate systems are supported.")
end

function _rotate_nodal_vector_result(
    v::VectorField,
    Q::Transformation
)
    P = v.model
    dim = P.dim
    ncomp = v.type == :v2D ? 2 : v.type == :v3D ? 3 : 0

    ncomp == dim ||
        error(
            "rotateResult: VectorField component count must match the " *
            "spatial dimension."
        )

    size(v.a, 1) == dim * P.non ||
        error("rotateResult: incompatible nodal VectorField size.")

    a = Q.T' * v.a

    return VectorField(
        Matrix{Float64}[],
        Matrix(a),
        copy(v.t),
        copy(v.numElem),
        v.nsteps,
        v.type,
        P,
        v.kind
    )
end

function _rotate_elementwise_vector_result(
    v::VectorField,
    Q::Transformation
)
    P = v.model
    dim = P.dim
    ncomp = v.type == :v2D ? 2 : v.type == :v3D ? 3 : 0

    ncomp == dim ||
        error(
            "rotateResult: VectorField component count must match the " *
            "spatial dimension."
        )

    gmsh.model.setCurrent(P.name)

    A = Vector{Matrix{Float64}}(undef, length(v.A))

    for e in eachindex(v.A)
        Ae = v.A[e]
        _, nodeTags, _, _ = gmsh.model.mesh.getElement(v.numElem[e])
        numNodes = length(nodeTags)

        size(Ae, 1) == dim * numNodes ||
            error(
                "rotateResult: incompatible local VectorField size for " *
                "element $(v.numElem[e])."
            )

        Be = similar(Ae)

        for (k, nodeTag) in enumerate(nodeTags)
            node = Int(nodeTag)
            rows = (k - 1) * dim + 1:k * dim
            Qnode = _result_coordinate_block(Q, node, dim)
            Be[rows, :] .= Qnode' * view(Ae, rows, :)
        end

        A[e] = Be
    end

    return VectorField(
        A,
        [;;],
        copy(v.t),
        copy(v.numElem),
        v.nsteps,
        v.type,
        P,
        v.kind
    )
end

function _rotate_nodal_tensor_result(
    A0::TensorField,
    Q::Transformation
)
    P = A0.model
    dim = P.dim

    size(A0.a, 1) == 9 * P.non ||
        error("rotateResult: incompatible nodal TensorField size.")

    a = similar(A0.a)

    for node in 1:P.non
        rows = 9 * (node - 1) + 1:9 * node
        Qnode = _result_coordinate_block(Q, node, dim)
        Q3 = _result_tensor_basis(Qnode, dim)

        for step in 1:A0.nsteps
            Aglobal = reshape(view(A0.a, rows, step), 3, 3)
            Alocal = Q3' * Aglobal * Q3
            a[rows, step] .= vec(Alocal)
        end
    end

    return TensorField(
        Matrix{Float64}[],
        a,
        copy(A0.t),
        copy(A0.numElem),
        A0.nsteps,
        A0.type,
        P,
        A0.kind
    )
end

function _rotate_elementwise_tensor_result(
    A0::TensorField,
    Q::Transformation
)
    P = A0.model
    dim = P.dim

    gmsh.model.setCurrent(P.name)

    A = Vector{Matrix{Float64}}(undef, length(A0.A))

    for e in eachindex(A0.A)
        Ae = A0.A[e]
        _, nodeTags, _, _ = gmsh.model.mesh.getElement(A0.numElem[e])
        numNodes = length(nodeTags)

        size(Ae, 1) == 9 * numNodes ||
            error(
                "rotateResult: incompatible local TensorField size for " *
                "element $(A0.numElem[e])."
            )

        Be = similar(Ae)

        for (k, nodeTag) in enumerate(nodeTags)
            node = Int(nodeTag)
            rows = 9 * (k - 1) + 1:9 * k
            Qnode = _result_coordinate_block(Q, node, dim)
            Q3 = _result_tensor_basis(Qnode, dim)

            for step in 1:A0.nsteps
                Aglobal = reshape(view(Ae, rows, step), 3, 3)
                Alocal = Q3' * Aglobal * Q3
                Be[rows, step] .= vec(Alocal)
            end
        end

        A[e] = Be
    end

    return TensorField(
        A,
        [;;],
        copy(A0.t),
        copy(A0.numElem),
        A0.nsteps,
        A0.type,
        P,
        A0.kind
    )
end

"""
    rotateResult(result; toCoordSys=CoordinateSystem[])

Express a vector or second-order tensor result in one or more local coordinate
systems.

The coordinate systems are defined with the same [`CoordinateSystem`](@ref)
objects used by [`solveField`](@ref). Multiple coordinate systems may be
supplied in `toCoordSys`; their nodal supports must be disjoint. Outside their
support the result remains expressed in the global Cartesian basis.

For a vector result, if `Q` maps local components to global components,

```math
\\mathbf v_\\mathrm{local} = Q^T \\mathbf v_\\mathrm{global}.
```

For a second-order tensor,

```math
\\mathbf A_\\mathrm{local}
= Q^T \\mathbf A_\\mathrm{global} Q.
```

Both nodal and elementwise `VectorField` and `TensorField` representations are
supported. The storage representation, element support, time grid and number of
time steps are preserved.

In 2D, the in-plane coordinate transformation is embedded into three
dimensions with the out-of-plane direction left unchanged when rotating a
`TensorField`.

# Arguments

- `result`: a `VectorField` or `TensorField` containing global Cartesian
  components.
- `toCoordSys`: vector of local coordinate systems created with
  [`CoordinateSystem`](@ref).

# Returns

A new field of the same concrete type and storage representation as `result`,
with components expressed in the requested local bases.

# Example

For a circular shaft aligned with the global z axis, cylindrical result
components can be obtained as

```julia
er = VectorField(U, "body", [
    (x, y, z) ->  x,
    (x, y, z) ->  y,
    0.0
])

eφ = VectorField(U, "body", [
    (x, y, z) -> -y,
    (x, y, z) ->  x,
    0.0
])

cs = CoordinateSystem(er, eφ)

u_cyl = rotateResult(u; toCoordSys=[cs])
σ_cyl = rotateResult(σ; toCoordSys=[cs])

uφ   = u_cyl[2]
τφz  = σ_cyl[2, 3]
```

The coordinate basis must be nondegenerate wherever it is active. For example,
the cylindrical radial direction is undefined on the shaft axis.
"""
function rotateResult(
    result::VectorField;
    toCoordSys=CoordinateSystem[]
)
    isempty(toCoordSys) && return VectorField(
        [copy(Ae) for Ae in result.A],
        copy(result.a),
        copy(result.t),
        copy(result.numElem),
        result.nsteps,
        result.type,
        result.model,
        result.kind
    )

    Q = _build_coordinate_transformation(result.model, toCoordSys)

    if isNodal(result)
        return _rotate_nodal_vector_result(result, Q)
    elseif isElementwise(result)
        return _rotate_elementwise_vector_result(result, Q)
    end

    error("rotateResult: VectorField contains neither nodal nor elementwise data.")
end

function rotateResult(
    result::TensorField;
    toCoordSys=CoordinateSystem[]
)
    isempty(toCoordSys) && return TensorField(
        [copy(Ae) for Ae in result.A],
        copy(result.a),
        copy(result.t),
        copy(result.numElem),
        result.nsteps,
        result.type,
        result.model,
        result.kind
    )

    Q = _build_coordinate_transformation(result.model, toCoordSys)

    if isNodal(result)
        return _rotate_nodal_tensor_result(result, Q)
    elseif isElementwise(result)
        return _rotate_elementwise_tensor_result(result, Q)
    end

    error("rotateResult: TensorField contains neither nodal nor elementwise data.")
end

"""
    rhs_in_solver_coordinates(rhs, Q)

Return a template field and the RHS matrix expressed in solver coordinates.
Ordinary RHS terms are local. Terms wrapped in `Global(...)` are transformed
from global Cartesian components by `Q'`.
"""
function rhs_in_solver_coordinates(
    rhs,
    Q
)
    local_part, global_part = _rhs_parts(rhs)
    template = _rhs_template(rhs)

    if local_part !== nothing && global_part !== nothing
        _check_rhs_compatibility(local_part, global_part)
    end

    B = zeros(eltype(template.a), size(template.a))

    if local_part !== nothing
        B .+= local_part.a
    end

    if global_part !== nothing
        if Q === nothing
            B .+= global_part.a
        else
            B .+= Q.T' * global_part.a
        end
    end

    return template, B
end


# =============================================================================
# Single-field system preparation and reconstruction
# =============================================================================

@inline function _shrink_csc!(A::SparseMatrixCSC)
    if VERSION >= v"1.11"
        sizehint!(A.rowval, length(A.rowval); shrink=true)
        sizehint!(A.nzval,  length(A.nzval);  shrink=true)
    end
    return A
end

"""
    _prepare_singlefield_system(K, rhs, support; mpc=MPC[], coordSys=[])

Prepare a single-field finite-element system for the common solve pipeline.

With a coordinate transformation `Q` and a kinematic transformation `T`,

    u_global = Q * T * u_reduced

and the reduced system is formed as

    K_reduced = T' * Q' * K * Q * T.

`coordSys` and MPC may be combined. In that case the MPC identifies local
components and the coordinate transformation gives those components their
global physical directions. With `reducedOrder=true`, `T` interpolates
the local components before `Q` rotates them at each node.
"""
function _prepare_singlefield_system(
    K0,
    rhs,
    support;
    mpc::Vector{MPC}=MPC[],
    coordSys=CoordinateSystem[]
)
    K = parent_system(K0)
    P = K.model

    K.problems === nothing ||
        error("prepare_singlefield_system: K must be a single-field SystemMatrix.")

    P === nothing &&
        error("prepare_singlefield_system: K has no associated Problem.")

    size(K.A, 1) == size(K.A, 2) ||
        error("prepare_singlefield_system: system matrix must be square.")

    template = _rhs_template(rhs)

    template.model === P ||
        error("prepare_singlefield_system: RHS and system matrix belong to different Problems.")

    size(template.a, 1) == size(K.A, 1) ||
        error("prepare_singlefield_system: incompatible matrix and RHS sizes.")

    Q = _build_coordinate_transformation(P, coordSys)

    if Q !== nothing && !(template isa VectorField)
        error("solveField: coordSys currently supports VectorField problems only.")
    end

    rhs_template, F0 = rhs_in_solver_coordinates(rhs, Q)
    nsteps = size(F0, 2)

    Afull = system_matrix_data(K0)
    A0 = Q === nothing ? Afull : Q.T' * Afull * Q.T

    fixed = constrainedDoFs(P, support)
    xDfield = applyBoundaryConditions(P, support; steps=nsteps)
    xD = xDfield.a

    T, R = field_transformation(P, mpc)

    fixed_eff, xD_eff = singlefield_mpc_bc_data_matrix(
        P,
        mpc,
        fixed,
        xD
    )

    T, R, rows = _solver_dirichlet_basis(K, T, R, fixed_eff)
    free_r, fixed_r, xD_r = reduced_bc_data_matrix(
        R,
        fixed_eff,
        xD_eff
    )
    _sem_check_dirichlet(T, fixed_r, view(xD_r, fixed_r, :), rows, view(xD_eff, rows, :))

    Kr = _project_system_matrix(A0, T)
    Br = T' * F0

    B = Br[free_r, :]

    if !isempty(fixed_r)
        B .-= Kr[free_r, fixed_r] * xD_r[fixed_r, :]
    end

    A = reduced_matrix_wrapper(K0, Kr[free_r, free_r])

    return (
        A=A,
        B=B,
        T=T,
        Q=Q,
        template=rhs_template,
        xD_r=xD_r,
        free_r=free_r,
        fixed_r=fixed_r,
        nr=size(T, 2)
    )
end

"""
    prepare_singlefield_system(K, rhs, support; mpc=MPC[], coordSys=[])

Prepare a single-field system without solving it.
"""
function prepare_singlefield_system(
    K::Union{SystemMatrix,SymmetricSystemMatrix},
    rhs::Union{_SolveFieldType,GlobalField,SolveRHS},
    support::Vector{BoundaryCondition};
    mpc::Vector{MPC}=MPC[],
    coordSys=CoordinateSystem[]
)
    return _prepare_singlefield_system(
        K,
        rhs,
        support;
        mpc=mpc,
        coordSys=coordSys
    )
end

"""
    reconstruct_singlefield_solution(Xfree, prepared)

Reconstruct the full nodal finite-element field from the reduced free-DOF
solution and return it in global Cartesian components.
"""
function reconstruct_singlefield_solution(
    Xfree,
    prepared
)
    nsteps = size(Xfree, 2)
    xr = zeros(eltype(Xfree), prepared.nr, nsteps)

    xr[prepared.free_r, :] .= Xfree

    if !isempty(prepared.fixed_r)
        xr[prepared.fixed_r, :] .= prepared.xD_r[prepared.fixed_r, :]
    end

    x_local = prepared.T * xr
    x_global = prepared.Q === nothing ? x_local : prepared.Q.T * x_local

    u = copy(prepared.template)
    u.a .= x_global

    # A field used as a load or initial-guess template may contain eigenmodes.
    # Solving a new linear system produces an ordinary field, not eigenmodes.
    if u.kind !== :field
        return typeof(u)(u.A, u.a, u.t, u.numElem,
                         u.nsteps, u.type, u.model, :field)
    end
    return u
end



# =============================================================================
# Multifield coordinate-system helpers
# =============================================================================

"""
    _build_multifield_coordinate_transformation(K, coordSys)

Build a block-diagonal full-space coordinate transformation for a multifield
system.

MPCs, boundary conditions, and unwrapped loads are interpreted in these local
component bases. `Global(...)` is the explicit exception for right-hand-side
data supplied in global Cartesian components.

Each `CoordinateSystem` identifies its field through `e1.model`. Fields
without a local coordinate system receive an identity block.
"""
function _build_multifield_coordinate_transformation(
    K::SystemMatrix,
    coordSys
)
    isempty(coordSys) && return nothing

    K.problems === nothing &&
        error(
            "_build_multifield_coordinate_transformation: " *
            "K must be a multifield SystemMatrix."
        )

    problems = K.problems

    for cs in coordSys
        cs isa CoordinateSystem ||
            error(
                "Coordinate systems must be created from VectorField " *
                "directions, e.g. CoordinateSystem(e1, e2)."
            )

        P = cs.e1.model

        any(Q -> Q === P, problems) ||
            error(
                "solveField: coordinate system refers to a field " *
                "that is not present in the multifield system."
            )

        if cs.e2 !== nothing
            cs.e2.model === P ||
                error(
                    "CoordinateSystem: e1 and e2 must belong to the same Problem."
                )
        end
    end

    Qblocks = SparseMatrixCSC{Float64,Int}[]

    for P in problems
        local_coordSys = [
            cs for cs in coordSys
            if cs.e1.model === P
        ]

        if isempty(local_coordSys)
            push!(
                Qblocks,
                spdiagm(0 => ones(Float64, ndofs(P)))
            )
            continue
        end

        P.pdim == P.dim ||
            error(
                "solveField: coordSys can only be attached to vector fields " *
                "with pdim == dim."
            )

        Qp = _build_coordinate_transformation(
            P,
            local_coordSys
        )

        push!(Qblocks, Qp.T)
    end

    Q = blockdiag(Qblocks...)
    dropzeros!(Q)

    return Q
end

"""
    rhs_in_multifield_solver_coordinates(rhs, Q)

Return the multifield `SystemVector` template and its matrix expressed in the
solver coordinate basis.

An unwrapped `SystemVector` is interpreted in local solver coordinates.
`Global(F)` marks a `SystemVector` as global Cartesian data and applies `Q'`.
A `SolveRHS{SystemVector}` may contain both local and global contributions.
"""
function rhs_in_multifield_solver_coordinates(
    rhs,
    Q
)
    local_part, global_part = _rhs_parts(rhs)
    template = _rhs_template(rhs)

    template isa SystemVector ||
        error(
            "rhs_in_multifield_solver_coordinates: RHS must be a SystemVector."
        )

    if local_part !== nothing && global_part !== nothing
        _check_rhs_compatibility(local_part, global_part)
    end

    B = zeros(Float64, size(template.a))

    if local_part !== nothing
        B .+= local_part.a
    end

    if global_part !== nothing
        if Q === nothing
            B .+= global_part.a
        else
            B .+= Q' * global_part.a
        end
    end

    return template, B
end


# =============================================================================
# Multifield system preparation and reconstruction
# =============================================================================

"""
    prepare_multifield_system(K, rhs, support; mpc=[], coordSys=[])

Prepare a block finite-element system for the common solve pipeline.

Each field receives its own kinematic transformation `Tᵢ` and restriction
`Rᵢ`. Coordinate-system transformations are assembled separately in the
original full space,

    Q = blockdiag(Q₁, Q₂, ...),

and the physical and reduced unknowns are related by

    x_global = Q * T * x_reduced.

Consequently,

    K_reduced = T' * Q' * K * Q * T.

Fields without a coordinate transformation receive an identity `Qᵢ`.
Reduced-order interpolation and field-specific MPCs act on the local
components of each field.

MPC relations are imposed on the local solver components. Therefore, if
master and slave DOFs use different local coordinate bases, the corresponding
global relation contains the relative rotation between those bases. This is
intentional and can represent rotated periodic or sector-symmetry relations.

The caller is responsible for assigning coordinate systems that give the
intended physical meaning to tied DOFs.
"""
function prepare_multifield_system(
    K0::Union{SystemMatrix,SymmetricSystemMatrix},
    rhs,
    support::Vector{BoundaryCondition};
    mpc::Vector{MPC}=MPC[],
    coordSys=CoordinateSystem[]
)
    K = parent_system(K0)

    K.problems === nothing &&
        error("prepare_multifield_system: K must be a multifield SystemMatrix.")

    template = _rhs_template(rhs)

    template isa SystemVector ||
        error("prepare_multifield_system: RHS must be a SystemVector.")

    template.problems === nothing &&
        error("prepare_multifield_system: RHS must be a multifield SystemVector.")

    K.problems == template.problems ||
        error(
            "prepare_multifield_system: Problem ordering mismatch between K and RHS."
        )

    size(K.A, 1) == size(K.A, 2) ||
        error("prepare_multifield_system: system matrix must be square.")

    size(template.a, 1) == size(K.A, 1) ||
        error("prepare_multifield_system: incompatible matrix and RHS sizes.")

    problems = K.problems
    offsets = K.offsets

    # ----------------------------------------------------------
    # 1) Coordinate basis in the original full multifield space
    # ----------------------------------------------------------

    Q = _build_multifield_coordinate_transformation(
        K,
        coordSys
    )

    rhs_template, F0 =
        rhs_in_multifield_solver_coordinates(
            rhs,
            Q
        )

    nsteps = size(F0, 2)

    Afull = system_matrix_data(K0)
    A0 = Q === nothing ? Afull : Q' * Afull * Q

    # ----------------------------------------------------------
    # 2) Full-space Dirichlet data
    #
    # With coordSys present the prescribed component values are
    # interpreted directly in the local solver basis.
    # ----------------------------------------------------------

    _, fixed, xD = multifield_bc_data(
        K,
        support;
        nsteps=nsteps
    )

    # ----------------------------------------------------------
    # 3) Transfer prescribed values through MPC relations
    # ----------------------------------------------------------

    fixed_eff, xD_eff = _multifield_mpc_bc_data(
        K,
        mpc,
        fixed,
        xD
    )

    # ----------------------------------------------------------
    # 4) Global field-wise reduction + MPC transformation
    # ----------------------------------------------------------

    T, R, prunable, protected =
        _multifield_mpc_transformation(
            K,
            mpc
        )

    # ----------------------------------------------------------
    # 5) Dirichlet data in the transformed space
    # ----------------------------------------------------------

    T, R, rows = _solver_dirichlet_basis(K, T, R, fixed_eff)
    free_r, fixed_r, xD_r = reduced_bc_data_matrix(
        R,
        fixed_eff,
        xD_eff
    )
    _sem_check_dirichlet(T, fixed_r, view(xD_r, fixed_r, :), rows, view(xD_eff, rows, :))

    # ----------------------------------------------------------
    # 6) Galerkin projection
    # ----------------------------------------------------------

    Kr = _project_system_matrix(A0, T)
    Br = T' * F0

    # ----------------------------------------------------------
    # 7) Remove intentional inactive MPC auxiliary DOFs
    # ----------------------------------------------------------

    free_r = _remove_inactive_mpc_dofs(
        Kr,
        Br,
        free_r,
        fixed_r,
        protected,
        prunable
    )

    # ----------------------------------------------------------
    # 8) Reduced free-DOF system
    # ----------------------------------------------------------

    B = Br[free_r, :]

    if !isempty(fixed_r)
        B .-= Kr[free_r, fixed_r] * xD_r[fixed_r, :]
    end

    A = reduced_matrix_wrapper(
        K0,
        Kr[free_r, free_r]
    )

    return (
        A=A,
        B=B,
        T=T,
        R=R,
        Q=Q,
        rhs_template=rhs_template,
        xD_r=xD_r,
        free_r=free_r,
        fixed_r=fixed_r,
        nr=size(T, 2),
        problems=problems,
        offsets=offsets,
        nsteps=nsteps,
        prunable=prunable,
        protected=protected
    )
end

"""
    reconstruct_multifield_solution(Xfree, prepared)

Reconstruct all physical fields from the reduced multifield solution.

For a one-field block system, return the field directly for backward
compatibility. For two or more fields, return a tuple ordered exactly as
`prepared.problems`.
"""
function reconstruct_multifield_solution(
    Xfree,
    prepared
)
    nsteps = size(Xfree, 2)
    xr = zeros(eltype(Xfree), prepared.nr, nsteps)

    xr[prepared.free_r, :] .= Xfree

    if !isempty(prepared.fixed_r)
        xr[prepared.fixed_r, :] .=
            prepared.xD_r[prepared.fixed_r, :]
    end

    x_local = prepared.T * xr
    x = prepared.Q === nothing ? x_local : prepared.Q * x_local

    results = Vector{Union{ScalarField,VectorField,TensorField}}(undef, length(prepared.problems))
    t = collect(0.0:(nsteps - 1))

    for (i, P) in enumerate(prepared.problems)
        offset = prepared.offsets[i]
        nloc = ndofs(P)
        xloc = Matrix(@view x[offset + 1:offset + nloc, :])

        if P.pdim == 1
            results[i] = ScalarField(
                Matrix{Float64}[],
                xloc,
                t,
                Int[],
                nsteps,
                :scalar,
                P
            )
        elseif P.pdim == 2 || P.pdim == 3
            type = P.pdim == 2 ? :v2D : :v3D
            results[i] = VectorField(
                Matrix{Float64}[],
                xloc,
                t,
                Int[],
                nsteps,
                type,
                P
            )
        elseif P.pdim == 9
            results[i] = TensorField(
                Matrix{Float64}[],
                xloc,
                t,
                Int[],
                nsteps,
                :tensor,
                P
            )
        else
            error(
                "reconstruct_multifield_solution: unsupported pdim $(P.pdim)."
            )
        end
    end

    return length(results) == 1 ?
        results[1] :
        tuple(results...)
end

function _resolve_solver(
    K,
    solver,
    iterative,
    ordering
    )
    if iterative !== nothing
        iterative isa Bool ||
            error("solveField: `iterative` must be `true`, `false`, or omitted.")

        solver === :auto ||
            error("solveField: use either `solver` or the legacy `iterative` keyword, not both.")

        iterative && return :cg
    end

    if ordering !== nothing
        ordering isa Bool ||
            error("solveField: `ordering` must be `true`, `false`, or omitted.")

        solver === :auto ||
            error("solveField: use either `solver` or the legacy `ordering` keyword, not both.")

        ordering || return :lu_no_ordering
    end

    return solver === :auto ? default_solver(K) : solver
end

function _resolve_preconditioner(A, solver, preconditioner)
    if !(solver in _ITERATIVE_SOLVERS)
        if preconditioner isa Symbol && preconditioner in (:auto, :none)
            return :none
        end

        error(
            "Preconditioners are only supported with iterative solvers."
        )
    end

    # A preconstructed preconditioner object is passed through unchanged.
    preconditioner isa Symbol || return preconditioner

    preconditioner in _PRECONDITIONERS ||
        error("Unknown preconditioner: $preconditioner. Hint: choose preconditioner=:auto, :none, :ich or :ilu, or pass a preconstructed preconditioner object.")

    preconditioner !== :auto && return preconditioner

    if solver === :cg
        A isa Union{Symmetric,Hermitian} ||
            error(
                "Automatic preconditioning for :cg requires a symmetric system. " *
                "Use symmetric matrix wrappers, specify a preconditioner explicitly, " *
                "or use preconditioner=:none."
            )

        return :ich

    elseif solver === :gmres
        return :ilu
    end

    return :none
end

function _solve_prepared_system(
    K,
    prepared;
    solver=:auto,
    iterative=nothing,
    ordering=nothing,
    preconditioner=:auto,
    solveroptions=(;),
    preconditioneroptions=(;)
    )
    solver0 = _resolve_solver(
        K,
        solver,
        iterative,
        ordering
    )

    return solve_linear_system(
        prepared.A,
        prepared.B;
        solver=solver0,
        preconditioner=preconditioner,
        solveroptions=solveroptions,
        preconditioneroptions=preconditioneroptions
    )
end


# =============================================================================
# Public solver API
# =============================================================================

"""
    solveField(
        K, rhs;
        support=BoundaryCondition[],
        mpc=MPC[],
        coordSys=CoordinateSystem[],
        solver=:auto,
        preconditioner=:auto,
        solveroptions=(;),
        preconditioneroptions=(;)
    )

Solve a linear single-field finite-element system.

The solution pipeline is

```text
prepare -> solve_linear_system -> reconstruct
```

and uses the transformation

```math
u_\\mathrm{global} = Q T u_\\mathrm{reduced},
```

where `Q` is the nodal coordinate-basis transformation and `T` contains
kinematic transformations such as reduced-order interpolation and MPCs.

# Right-hand side

`rhs` may be a `ScalarField`, `VectorField`, `TensorField`, `Global(...)`
wrapper, or a symbolic sum of local and global load terms. Multiple
right-hand sides are supported columnwise. Return a nodal field of the RHS
container type in global coordinates, with one solution per input column.
`support`, `mpc`, and `coordSys` must refer to the matrix's field. Matrices and
input RHS values are not overwritten by boundary-condition elimination.

With `coordSys` present, ordinary loads and prescribed component values are
interpreted in the local solver basis. `Global(...)` marks right-hand-side
data that are supplied in global Cartesian components.

# Coordinate systems and MPCs

MPCs identify local solver components. Therefore master and slave nodes may
deliberately use different local bases. In global coordinates the relation is

```math
u_{g,s} = Q_s Q_m^T u_{g,m},
```

which can represent rotated periodic or sector-symmetry constraints.

With `reducedOrder=true`, order reduction acts on the local components.
A spatially varying coordinate system can change the polynomial variation
of the reconstructed Cartesian components.

# Linear solvers

`solver` may be `:auto`, `:backslash`, `:lu`, `:lu_no_ordering`,
`:cholesky`, `:qr`, `:cg`, `:ldlt`, or `:gmres`.

For an ordinary `SystemMatrix`, `solver=:auto` uses Julia's sparse backslash
solver. For `Symmetric(K)`, `:auto` attempts a Cholesky factorization first. If
the constrained system is not positive definite, a warning is emitted and the
solve falls back to sparse LU. Explicit `solver=:cholesky` never falls back.

The iterative solvers are optional extensions:

- `solver=:cg` is intended for symmetric positive-definite systems. With
  `preconditioner=:auto`, a symmetric system uses incomplete Cholesky (`:ich`).
- `solver=:gmres` is suitable for general nonsymmetric systems. With
  `preconditioner=:auto`, incomplete LU (`:ilu`) is used.

`IterativeSolvers.jl` must be loaded for `:cg` and `:gmres`. The automatic
`:ich` and `:ilu` preconditioners additionally require `Preconditioners.jl` and
`IncompleteLU.jl`, respectively.

Use `preconditioner=:none` to disable preconditioning. Alternatively, a
preconstructed preconditioner object may be supplied directly.

`solveroptions` is a `NamedTuple` containing native options of the selected
iterative solver, for example

```julia
solveroptions=(reltol=1e-8, maxiter=5000)
```

An iterative solver that does not converge raises
[`LinearSolveConvergenceError`](@ref), including when called from a transient
solver. To accept its last iterate with a warning, explicitly pass
`solveroptions=(reltol=1e-8, maxiter=5000, on_failure=:warn)`.

The options `log`, `Pl`, `Pr`, and `initially_zero` are managed internally by
LowLevelFEM. `preconditioneroptions` similarly contains options used when
constructing the selected symbolic preconditioner. These option containers are
only accepted for iterative solvers, so misspelled or irrelevant solver
configuration is not ignored silently.

A practical starting point is:

| Problem / matrix type | Suggested solver | Suggested preconditioner |
|:--|:--|:--|
| General small or medium sparse system | `:backslash` | none |
| Symmetric positive-definite system | `:cholesky` or `:cg` | `:ich` for CG |
| Large linear-elasticity system | `:cg` | `:ich` |
| General nonsymmetric system | `:gmres` | `:ilu` |
| Symmetric indefinite / saddle-point system | direct solver | none |

These are starting recommendations rather than automatic classifications.
LowLevelFEM does not inspect the assembled matrix to choose an iterative method
for the user.

The legacy keywords `iterative` and `ordering` are still accepted for backward
compatibility. `iterative=true` selects conjugate gradient; `ordering=false`
selects LU without column reordering. New code should prefer `solver`.
"""
function solveField(
    K::Union{SystemMatrix,SymmetricSystemMatrix},
    rhs::Union{_SolveFieldType,GlobalField,SolveRHS};
    support::Vector{BoundaryCondition}=BoundaryCondition[],
    mpc::Vector{MPC}=MPC[],
    coordSys=CoordinateSystem[],
    solver=:auto,
    iterative=nothing,
    ordering=nothing,
    preconditioner=:auto,
    solveroptions=(;),
    preconditioneroptions=(;)
)
    prepared = prepare_singlefield_system(
        K,
        rhs,
        support;
        mpc=mpc,
        coordSys=coordSys
    )

    Xfree = _solve_prepared_system(
        K,
        prepared;
        solver=solver,
        iterative=iterative,
        ordering=ordering,
        preconditioner=preconditioner,
        solveroptions=solveroptions,
        preconditioneroptions=preconditioneroptions
    )

    return reconstruct_singlefield_solution(
        Xfree,
        prepared
    )
end


"""
    solveField(K, rhs::SystemVector; kwargs...)

Solve a linear multifield finite-element system.

Full-order and reduced-order fields may be mixed in the same block system.
Each field may have its own MPCs and local coordinate systems. A field using
`reducedOrder=true` interpolates its local components before reconstructing
the Cartesian result.

For a multifield system,

```math
x_\\mathrm{global} = Q T x_\\mathrm{reduced},
```

with block-diagonal field-wise coordinate transformation `Q`. MPC relations
are imposed on local solver components, so deliberately different master and
slave bases naturally produce rotated periodic relations.

`rhs` may be a `SystemVector`, `Global(rhs)`, or a symbolic sum containing
local and global `SystemVector` contributions. Multiple right-hand sides are
supported. Return a tuple of nodal solution fields in the `K.problems`
block order. A one-block multifield system returns its field directly.
Boundary conditions in a mixed system must identify their `Problem` with
`field=P` or `problem=P`.

The solver interface is the same as for the single-field method. In
particular, `solveroptions` contains native options of the selected iterative
solver and `preconditioneroptions` contains options for a symbolic
preconditioner constructed by LowLevelFEM.

Mixed and Lagrange-multiplier formulations may produce symmetric indefinite
saddle-point systems. Such systems are not suitable for Cholesky or CG merely
because the assembled matrix is symmetric; a direct solver is currently the
recommended default unless an appropriate specialized iterative method and
preconditioner are selected explicitly.
"""
function solveField(
    K::Union{SystemMatrix,SymmetricSystemMatrix},
    rhs::Union{
        SystemVector,
        GlobalField{<:SystemVector},
        SolveRHS{SystemVector}
    };
    support::Vector{BoundaryCondition}=BoundaryCondition[],
    mpc::Vector{MPC}=MPC[],
    coordSys=CoordinateSystem[],
    solver=:auto,
    iterative=nothing,
    ordering=nothing,
    preconditioner=:auto,
    solveroptions=(;),
    preconditioneroptions=(;)
    )
    prepared = prepare_multifield_system(
        K,
        rhs,
        support;
        mpc=mpc,
        coordSys=coordSys
    )

    Xfree = _solve_prepared_system(
        K,
        prepared;
        solver=solver,
        iterative=iterative,
        ordering=ordering,
        preconditioner=preconditioner,
        solveroptions=solveroptions,
        preconditioneroptions=preconditioneroptions
    )

    return reconstruct_multifield_solution(
        Xfree,
        prepared
    )
end
