# Nonlinear weak forms. Only the local response is differentiated; the
# existing field, coefficient and sparse assembly storage stays Float64.
export Nonlinear

"""
    Nonlinear(f)

Wrap a pointwise physical response `f` for automatic linearization of a weak
form. Calling the wrapper on numerical arguments calls `f` directly. Calling
it with operator applications to a nodal field constructs a deferred
Gauss-point response. For example, with `B = SymGrad(U)`:

```julia
using ForwardDiff
σ = Nonlinear(ε -> D * ε + α * dot(ε, ε) * ε)
r, K = ∫(B' ⋅ σ(B(u)); Ω="body")
```

The integral returns the internal/residual nodal field and its consistent
tangent `SystemMatrix`, both evaluated at `u`. Load ForwardDiff to assemble
the tangent. The response function must accept generic real numbers (including
dual numbers) and return a real scalar, vector or matrix with the number of
components expected by the test operator. Operator arguments with one output
component are scalars; others are vectors in the existing DSL component order.
Matrices returned by the response are flattened in column-major order.

Several operator arguments of the same single-step nodal solution can be
supplied, e.g. `q(T(t), Grad(T)(t))`. Fixed numeric and ScalarField coefficients
(including mixed coefficient matrices) can also be explicit response arguments.
They are held constant in differentiation. No Gauss-point history is stored.
"""
struct Nonlinear{F}
    fun::F
end

const _NonlinearField = Union{ScalarField,VectorField,TensorField}

struct _NonlinearArgument{O,F}
    op::O
    field::F
end

function _nonlinear_argument(op, field::_NonlinearField)
    isNodal(field) && field.nsteps == 1 && size(field.a) == (ndofs(field.model), 1) ||
        throw(ArgumentError("Nonlinear operator arguments require a single-step nodal field."))
    for term in _side_terms(op)
        a, _ = _op_and_mats(term.chain)
        a.P === field.model ||
            throw(ArgumentError("Nonlinear operator and field must refer to the same Problem."))
        term.transposed && throw(ArgumentError("A nonlinear input operator must not be transposed."))
    end
    return _NonlinearArgument(op, field)
end

# The VectorField/OpApplied call is shared with the existing ContactGap
# postprocessing method in contact.jl.
(op::OpApplied)(u::Union{ScalarField,TensorField}) = _nonlinear_argument(op, u)
(op::Union{MatrixChain,ChainSum,ChainSumTerm})(u::_NonlinearField) = _nonlinear_argument(op, u)
(P::Problem)(u::_NonlinearField) = Id(P)(u)

struct _NonlinearResponse{F,A}
    fun::F
    args::A
end

function (law::Nonlinear)(args...)
    any(a -> a isa _NonlinearArgument, args) ||
        return law.fun(args...)
    return _NonlinearResponse(law.fun, args)
end

struct _NonlinearTerm{A,R}
    test::A
    response::R
end

⋅(a::Union{OpApplied,MatrixChain}, r::_NonlinearResponse) = _NonlinearTerm(a, r)
⋅(a::Union{ChainSum,ChainSumTerm,TransposedChain}, r::_NonlinearResponse) = _NonlinearTerm(a, r)

# Coefficients following a transposed compound test operator are still
# ordinary known matrix-chain factors, just like in the bilinear DSL.
function ⋅(a::CompoundChain, r::_NonlinearResponse)
    terms = map(_side_terms(a.left)) do t
        op, mats = _op_and_mats(t.chain)
        ChainSumTerm(MatrixChain(op, vcat(mats, a.mats)), t.gauss)
    end
    return _NonlinearTerm(ChainSum(terms), r)
end

# Keep the optional dependency out of the core package.
_nonlinear_jacobian(f, x) =
    error("Nonlinear tangent assembly requires ForwardDiff. Install and load it with `using ForwardDiff`.")

# MatrixChain stores the factors on the test side, i.e. G' * A₁ * … .
# The corresponding operator acting on a solution is … * A₁' * G.
function _prepare_nonlinear_operator(op, P, domain; input=false)
    terms = _side_terms(op)
    isempty(terms) && throw(ArgumentError("Empty nonlinear operator."))
    return map(terms) do t
        a, mats = _op_and_mats(t.chain)
        a.P === P || throw(ArgumentError("Nonlinear assembly currently supports one Problem per integral."))
        input && t.transposed && throw(ArgumentError("A nonlinear input operator must not be transposed."))
        a.op isa ContactGapOp && throw(ArgumentError("ContactGap is not supported in nonlinear DSL assembly."))
        (op=a.op, factors=map(m -> _prepare_coefficient(m, domain), mats))
    end
end

function _nonlinear_operator_at_gp(terms, P, k, h, dh, nn, Jac, elem)
    B = nothing
    for term in terms
        op = term.op
        G = zeros(op_outdim(op, P), nn * P.pdim)
        if op isa SurfaceSymGradOp
            t1, t2 = surface_basis_from_J(Jac, k)
            build_B!(G, op, P, k, h, dh, nn, t1, t2)
        elseif op isa Union{AxialGradOp,TangentialGradOp}
            t = view(Jac, 1:P.dim, 3k-2)
            build_B!(G, op, P, k, h, dh, nn, t / norm(t))
        else
            build_B!(G, op, P, k, h, dh, nn)
        end
        for factor in term.factors
            C = _eval_coefficient_at_gp(factor, elem, view(h, :, k))
            G = C' * G
        end
        B = B === nothing ? G : B + G
    end
    return B
end

# A constant response argument is evaluated using the existing coefficient
# infrastructure, not passed as an LLFEM field to the differentiated function.
struct _NonlinearFixed{T}
    value::T
end
_prepare_nonlinear_arg(a::_NonlinearArgument, P, dom) =
    _prepare_nonlinear_operator(a.op, P, dom; input=true)
_prepare_nonlinear_arg(a, P, dom) = _NonlinearFixed(_prepare_coefficient(a, dom))

_nonlinear_fixed_at_gp(a, elem, h) = _eval_coefficient_at_gp(a, elem, h)
_nonlinear_fixed_at_gp(a::AbstractVector, elem, h) =
    map(v -> _nonlinear_fixed_at_gp(v, elem, h), a)

_nonlinear_components(x::Real) = [x]
_nonlinear_components(x::AbstractArray{<:Real}) = vec(x)
_nonlinear_components(x) = throw(ArgumentError("Nonlinear response must return a real scalar, vector or matrix."))

# Pack just the local operator values (typically 1–9 components per input),
# differentiate the response, and apply the chain rule to the local DOFs.
function _nonlinear_gp_response(fun, args, P, ue, k, h, dh, nn, Jac, elem)
    maps = Matrix{Float64}[]
    z = Float64[]
    slots = map(args) do arg
        if arg isa _NonlinearFixed
            return _NonlinearFixed(_nonlinear_fixed_at_gp(arg.value, elem, view(h, :, k)))
        end
        B = _nonlinear_operator_at_gp(arg, P, k, h, dh, nn, Jac, elem)
        push!(maps, B)
        start = length(z) + 1
        append!(z, B * ue)
        return start:length(z)
    end
    decode(x, slot::_NonlinearFixed) = slot.value
    decode(x, slot::UnitRange) = length(slot) == 1 ? x[first(slot)] : x[slot]
    evaluate(x) = _nonlinear_components(fun(map(s -> decode(x, s), slots)...))
    value = evaluate(z)
    derivative = _nonlinear_jacobian(evaluate, z)
    return value, derivative * reduce(vcat, maps)
end

function _nonlinear_gradients!(ws, P, edim, nn, nip, grad)
    dh = ws.∂h
    fill!(dh, 0)
    edim == 0 && return dh
    for k in 1:nip
        J = view(ws.Jac, 1:P.dim, 3k-2:3k-3+edim)
        transform = edim == P.dim ? inv(J)' : J * inv(J' * J)
        for a in 1:nn
            dh[:, (k-1)*nn+a] .= transform * view(grad, 3a-2:3a-3+edim, k)
        end
    end
    return dh
end

function _nonlinear_rule(term, gauss)
    gauss !== :auto && return gauss
    rules = Any[t.gauss for t in _side_terms(term.test)]
    for arg in term.response.args
        arg isa _NonlinearArgument || continue
        append!(rules, [t.gauss for t in _side_terms(arg.op)])
    end
    return all(==(first(rules)), rules) ? first(rules) : :full
end

"""
    ∫(term::_NonlinearTerm; Ω=nothing, Γ=nothing, weight=nothing,
      gauss=:auto, threads=:auto)

Assemble the residual and its consistent tangent in one pass through a
nonlinear weak form, using the existing geometry, coefficient and operator
conventions. The first implementation supports a single Problem per integral
and a common quadrature rule for the entire nonlinear expression. `:auto`
uses a shared per-operator rule if all agree, otherwise full integration.
Explicit `gauss` overrides this choice. GLL and contact are not supported.
The return values can be used in the ordinary `solveField(K, f-r)` correction
step. The caller manages convergence, load increments and boundary conditions.
"""
function ∫(term::_NonlinearTerm; Ω=nothing, Γ=nothing, weight=nothing,
           gauss=:auto, threads=:auto)
    args = term.response.args
    firstarg = first(a for a in args if a isa _NonlinearArgument)
    u = firstarg.field
    P = u.model
    for a in args
        a isa _NonlinearArgument || continue
        a.field === u || throw(ArgumentError("All nonlinear arguments must use the same nodal solution field."))
    end
    Base.get_extension(@__MODULE__, :LowLevelFEMForwardDiffExt) === nothing &&
        error("Nonlinear tangent assembly requires `using ForwardDiff`.")
    gmsh.model.setCurrent(P.name)
    dom = _domain_spec(; Ω, Γ)
    dom !== nothing && _check_domain_dim(P, dom)
    rule = _nonlinear_rule(term, gauss)
    rule === :gll && throw(ArgumentError("GLL quadrature is not implemented for nonlinear forms."))
    workers = resolve_num_threads(threads)
    K = build_csc_pattern(P, P; domain=dom)
    coordinates = dense_node_coordinates(P)
    values = [i == 1 ? K.nzval : zeros(length(K.nzval)) for i in 1:workers]
    residuals = [zeros(ndofs(P)) for _ in 1:workers]
    domains = dom === nothing ? [DomainSpec(:Ω, mat.phName) for mat in P.material] : [dom]

    for domain in domains
        _check_domain_dim(P, domain)
        test = _prepare_nonlinear_operator(term.test, P, domain)
        inputs = map(a -> _prepare_nonlinear_arg(a, P, domain), args)
        W = weight === nothing ? nothing : _prepare_coefficient(weight, domain)
        for (edim, etag) in gmsh.model.getEntitiesForPhysicalName(domain.name)
            types, tags, connectivity = gmsh.model.mesh.getElements(edim, etag)
            for i in eachindex(types)
                et = types[i]
                _, _, order, nn_raw, _, _ = gmsh.model.mesh.getElementProperties(et)
                nn = Int(nn_raw)
                points, weights = gmsh.model.mesh.getIntegrationPoints(et, _weakform_integration_rule(et, order, rule))
                nip = length(weights)
                _, basis, _ = gmsh.model.mesh.getBasisFunctions(et, points, "Lagrange")
                _, gradbasis, _ = gmsh.model.mesh.getBasisFunctions(et, points, "GradLagrange")
                h = reshape(basis, :, nip)
                grad = reshape(gradbasis, :, nip)
                nd = nn * P.pdim
                _run_workers(workers) do worker
                    ws = OperatorWorkspace(P.dim, nn, nip, 1, 1, nd, nd)
                    re = zeros(nd)
                    Ke = ws.Ke
                    for e in _worker_range(length(tags[i]), workers, worker)
                        elem = tags[i][e]
                        offset = (e-1)*nn
                        dofs = [P.pdim*(Int(connectivity[i][offset+a])-1)+c
                                for c in 1:P.pdim, a in 1:nn] |> vec
                        ue = view(u.a, dofs, 1)
                        if edim == 0
                            fill!(ws.Jac, 0)
                            fill!(ws.jacDet, 1)
                        else
                            compute_element_geometry!(ws, coordinates, connectivity[i], offset,
                                nn, nip, P.dim, edim, grad)
                        end
                        dh = _nonlinear_gradients!(ws, P, edim, nn, nip, grad)
                        fill!(re, 0)
                        fill!(Ke, 0)
                        for k in 1:nip
                            B = _nonlinear_operator_at_gp(test, P, k, h, dh, nn, ws.Jac, elem)
                            s, dsdu = _nonlinear_gp_response(term.response.fun, inputs,
                                P, ue, k, h, dh, nn, ws.Jac, elem)
                            length(s) == size(B, 1) ||
                                throw(DimensionMismatch("Nonlinear response and test operator have different output sizes."))
                            wcoef = W === nothing ? 1.0 : _eval_coefficient_at_gp(W, elem, view(h, :, k))
                            wcoef isa Number || throw(ArgumentError("Nonlinear weight must be scalar."))
                            w = ws.jacDet[k] * weights[k] * wcoef
                            re .+= (B' * s) * w
                            Ke .+= (B' * dsdu) * w
                        end
                        for (a, row) in enumerate(dofs)
                            residuals[worker][row] += re[a]
                        end
                        for (b, col) in enumerate(dofs), (a, row) in enumerate(dofs)
                            p = find_csc_position(K.rowval, K.colptr[col], K.colptr[col+1]-1, row)
                            values[worker][p] += Ke[a,b]
                        end
                    end
                end
            end
        end
    end
    reduce_csc_buffers!(K.nzval, values, workers)
    r = reduce(+, residuals)
    dropzeros!(K)
    return typeof(u)([], reshape(r, :, 1), [0], [], 1, u.type, P), SystemMatrix(K, P)
end
