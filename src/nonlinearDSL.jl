# Nonlinear weak forms. Only the local response is differentiated; the
# existing field, coefficient and sparse assembly storage stays Float64.
export Nonlinear, Potential, Gradient, Derivative

"""
    Gradient(ψ, F::AbstractArray)

Differentiate a scalar-valued function `ψ` with respect to the components of
`F`. The result has the shape and component ordering of `F`. For a free
energy per reference volume, `Gradient(ψ, F)` gives the first Piola stress
when `F` is the deformation-gradient matrix.

Load `ForwardDiff` to enable this operation. It supports nested automatic
differentiation, including the consistent tangent in `Nonlinear` forms.
For a mixed energy, hold the pressure fixed with
`Gradient(H -> ψ(H, p), F)`. Use [`Derivative`](@ref) for a scalar argument.
"""
function Gradient end

"""
    Derivative(ψ, p::Real)

Differentiate a scalar-valued function with respect to a scalar argument.
For a mixed free energy, `Derivative(q -> ψ(F, q), p)` gives ∂ψ/∂p with
`F` held fixed. Load `ForwardDiff` to enable this operation.
"""
function Derivative end

Gradient(ψ, F::AbstractArray) =
    error("Gradient requires ForwardDiff. Load it with `using ForwardDiff`.")
Derivative(ψ, p) =
    error("Derivative requires ForwardDiff. Load it with `using ForwardDiff`.")

function _check_assembly_mode(mode)
    mode === :auto || mode === :interactive || mode === :production ||
        throw(ArgumentError("Assembly mode must be :auto, :interactive or :production."))
    return mode
end

"""
    Nonlinear(f; mode=:auto)

Wrap a pointwise physical response `f` for automatic linearization of a weak
form. Calling the wrapper on numerical arguments calls `f` directly. Calling
it with operator applications to a nodal field constructs a deferred
quadrature-point response. For example, with `B = SymGrad(U)`:

```julia
using ForwardDiff
σ = Nonlinear(ε -> D * ε + α * dot(ε, ε) * ε)
r, K = ∫(B' ⋅ σ(B(u)); Ω="body")
```

The integral returns the residual and its consistent tangent
`SystemMatrix`. For one field the residual is a nodal field; for coupled
fields it is a `SystemVector` and the tangent is a block `SystemMatrix`.
Load ForwardDiff to assemble the tangent. The response function must accept generic real numbers (including
dual numbers) and return a real scalar, vector or matrix with the number of
components expected by the test operator. Operator arguments with one output
component are scalars; others are vectors in the existing DSL component order.
Matrices returned by the response are flattened in column-major order.
Input vectors are worker-local scratch buffers. Copy them if you need to
retain their values beyond a pointwise call.

Several operator arguments can be supplied, including different nodal
solutions on the same mesh, e.g. `q(T(t), Grad(U)(u))`. Fixed numeric and ScalarField coefficients
(including mixed coefficient matrices) can also be explicit response arguments.
They are held constant in differentiation. No Gauss-point history is stored.

The default `:auto` shares compiled assembly code across responses for direct
integration. In a Newton assembly callback with `steps > 1`, it specializes
on the response type. Use `:interactive` to always favor fast startup or
`:production` for repeated assembly in your own loop. As with [`Potential`](@ref),
the mode does not change the quadrature or differentiation rules.
"""
struct Nonlinear{F}
    fun::F
    mode::Symbol

    Nonlinear{F}(fun; mode=:production) where {F} = new{F}(fun, _check_assembly_mode(mode))
end

Nonlinear(fun; mode=:auto) = Nonlinear{typeof(fun)}(fun; mode)

"""
    Potential(ψ; mode=:auto)

Wrap a scalar potential density `ψ` for variational assembly with ForwardDiff.
Pass the current nodal fields through the operators used in the density:

```julia
using ForwardDiff
G = Grad(U)
r, K = ∫(Potential(ψ)(G(u), Q(p)); Ω="body")
```

The integral assembles the first and second variations of the potential
as the residual and consistent tangent. Each state operator also supplies
its test operator. Fields appear in the order of their first occurrence,
and several operators can act on the same field. One-component operators
pass scalars. Operators with multiple components pass vectors in DSL order.
Explicit coefficient arguments are held fixed in both variations.
Input vectors are reused between quadrature points. Copy them before
retaining them outside the density.

With bare operators instead of current states, e.g. `∫(Potential(ψ)(G); Ω="body")`,
the integral creates an [`EnergyFunctional`](@ref) for later evaluation.

Choose how Julia compiles the assembly for this density.

- `:interactive` shares compiled assembly code across different formulas.
  Use this when editing a model in a notebook.
- `:production` specializes assembly on the density's concrete type. The
  first call can take longer, but repeated assembly can be faster.
- `:auto` (default) uses `:interactive` for direct evaluations and linear
  solves. Newton solves of energy functionals use `:production` when the
  requested number of load steps is greater than one.

The mode leaves the energy, quadrature and differentiation rules unchanged.

The density must return a real scalar and accept ForwardDiff dual numbers.
A call with numerical arguments evaluates the density directly. Use
[`Nonlinear`](@ref) to assemble an explicitly defined pointwise response.
"""
struct Potential{F}
    fun::F
    mode::Symbol

    Potential{F}(fun; mode=:production) where {F} = new{F}(fun, _check_assembly_mode(mode))
end

Potential(fun; mode=:auto) = Potential{typeof(fun)}(fun; mode)

# Erase the callable type only at the assembly boundary. Numeric calls keep
# the original callable, including callable structs that do not subtype Function.
struct _SharedLaw
    fun::Any
    automatic::Bool
end
(law::_SharedLaw)(args...) = law.fun(args...)
_assembly_law(law::Union{Nonlinear,Potential}) = law.mode === :production ? law.fun :
    _SharedLaw(law.fun, law.mode === :auto)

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
    return _NonlinearResponse(_assembly_law(law), args)
end

abstract type _NonlinearExpr end

struct _NonlinearTerm{A,R} <: _NonlinearExpr
    test::A
    response::R
end

function (law::Potential)(args...)
    any(a -> a isa _EnergyOperator, args) && return _energy_density(law, args)
    any(a -> a isa _NonlinearArgument, args) ||
        return law.fun(args...)
    return _NonlinearTerm(nothing, _NonlinearResponse(_assembly_law(law), args))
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

# A nonlinear sum keeps its linear and nonlinear terms unevaluated until
# integration. In particular, a bilinear term contributes both K*u and K.
struct _NonlinearSum{A,B} <: _NonlinearExpr
    a::A
    b::B
end
struct _NonlinearScale{C,T} <: _NonlinearExpr
    scale::C
    term::T
end
const _NonlinearLinearExpr = Union{BilinearTerm,CompoundBilinear,WeakExpr,LinearTerm,MatrixChain,WeightedTerm}
+(a::_NonlinearExpr, b::Union{_NonlinearExpr,_NonlinearLinearExpr}) = _NonlinearSum(a,b)
+(a::_NonlinearLinearExpr, b::_NonlinearExpr) = _NonlinearSum(a,b)
-(a::_NonlinearExpr) = _NonlinearScale(-1.0,a)
-(a::_NonlinearExpr, b::Union{_NonlinearExpr,_NonlinearLinearExpr}) = a + _NonlinearScale(-1.0,b)
-(a::_NonlinearLinearExpr, b::_NonlinearExpr) = a + (-b)
*(c::Union{Number,ScalarField}, a::_NonlinearExpr) = _NonlinearScale(c,a)
*(a::_NonlinearExpr, c::Union{Number,ScalarField}) = c*a

_nl_weight(w, c) = w === nothing ? c : w*c

function _nonlinear_terms!(entries, expr, weight)
    if expr isa Union{_NonlinearSum,WeakSum}
        _nonlinear_terms!(entries, expr.a, weight)
        _nonlinear_terms!(entries, expr.b, weight)
    elseif expr isa _NonlinearScale
        _nonlinear_terms!(entries, expr.term, _nl_weight(weight,expr.scale))
    elseif expr isa WeakTerm
        _nonlinear_terms!(entries, expr.term, _nl_weight(weight,expr.coef))
    elseif expr isa WeightedTerm
        _nonlinear_terms!(entries, expr.term, _nl_weight(weight,expr.weight))
    else
        push!(entries, (expr,weight))
    end
    return entries
end

# Keep the optional dependency out of the core package.
_nonlinear_ad_workspace(f, x) =
    error("Nonlinear tangent assembly requires ForwardDiff. Install and load it with `using ForwardDiff`.")
function _nonlinear_value_jacobian! end

# An operator plan stores the underlying base operator indices and known
# coefficient factors. Identical base matrices are evaluated only once at
# each Gauss point and each worker has its own reusable buffers.
struct _NLOperatorPart
    base::Int
    factors::Vector{Any}
    rows::Vector{Int}
end
struct _NLOperatorPlan
    parts::Vector{_NLOperatorPart}
    outdim::Int
    pdim::Int
end

function _prepare_nonlinear_operator(terms, P, domain, bases; input=false)
    isempty(terms) && throw(ArgumentError("Empty nonlinear operator."))
    parts = _NLOperatorPart[]
    outdim = 0
    for t in terms
        a, mats = _op_and_mats(t.chain)
        a.P === P || throw(ArgumentError("Invalid nonlinear operator field grouping."))
        input && t.transposed && throw(ArgumentError("A nonlinear input operator must not be transposed."))
        a.op isa ContactGapOp && throw(ArgumentError("ContactGap is not supported in nonlinear DSL assembly."))
        base = findfirst(b -> b[1] === P && b[2] === a.op, bases)
        if base === nothing
            push!(bases, (P,a.op))
            base = length(bases)
        end
        factors = Any[_prepare_coefficient(m,domain) for m in mats]
        rows = Int[]
        n = op_outdim(a.op,P)
        for C in factors
            if C isa AbstractMatrix
                size(C,1) == n || throw(DimensionMismatch("Incompatible nonlinear operator coefficient size."))
                n = size(C,2)
            end
            push!(rows,n)
        end
        outdim == 0 && (outdim=n)
        n == outdim || throw(DimensionMismatch("Nonlinear compound operator terms have different output sizes."))
        push!(parts,_NLOperatorPart(base,factors,rows))
    end
    return _NLOperatorPlan(parts,outdim,P.pdim)
end

function _nl_base_matrices!(matrices, bases, k, h, dh, nn, Jac)
    for (G,(P,op)) in zip(matrices,bases)
        if op isa SurfaceSymGradOp
            t1,t2 = surface_basis_from_J(Jac,k)
            build_B!(G,op,P,k,h,dh,nn,t1,t2)
        elseif op isa Union{AxialGradOp,TangentialGradOp}
            t = view(Jac,1:P.dim,3k-2)
            build_B!(G,op,P,k,h,dh,nn,t/norm(t))
        else
            build_B!(G,op,P,k,h,dh,nn)
        end
    end
    return nothing
end

# Local chain and sum buffers are allocated once per worker/element type.
function _nl_operator_workspace(plan,nn)
    nd = nn*plan.pdim
    return (products=[[zeros(n,nd) for n in part.rows] for part in plan.parts],
            sum=length(plan.parts)>1 ? zeros(plan.outdim,nd) : zeros(0,0))
end

function _nonlinear_operator_at_gp!(ws,plan,base_matrices,elem,hgp)
    B = nothing
    for (i,part) in enumerate(plan.parts)
        G = base_matrices[part.base]
        for (j,factor) in enumerate(part.factors)
            C = _eval_coefficient_at_gp(factor,elem,hgp)
            dest = ws.products[i][j]
            if C isa Number
                dest .= C .* G
            else
                mul!(dest,transpose(C),G)
            end
            G = dest
        end
        if B === nothing
            if length(plan.parts)==1
                return G
            end
            copyto!(ws.sum,G)
            B=ws.sum
        else
            B .+= G
        end
    end
    return B
end

struct _NonlinearFixed{T}
    value::T
end
struct _NLInput
    plan::_NLOperatorPlan
    trial::Int
    range::UnitRange{Int}
end
_nonlinear_fixed_at_gp(a, elem, h) = _eval_coefficient_at_gp(a, elem, h)
_nonlinear_fixed_at_gp(a::AbstractVector, elem, h) = map(v -> _nonlinear_fixed_at_gp(v,elem,h),a)
_nonlinear_components(x::Real) = [x]
_nonlinear_components(x::AbstractArray{<:Real}) = vec(x)
_nonlinear_components(x) = throw(ArgumentError("Nonlinear response must return a real scalar, vector or matrix."))

# A typed callable and its slots are stable throughout a worker's loop, so
# ForwardDiff can reuse the same tagged configuration and result buffers.
struct _NLScalarSlot
    i::Int
end
mutable struct _NLVectorSlot
    range::UnitRange{Int}
    buffer::Any
end
mutable struct _NLFixedSlot{T}
    value::T
end
_nl_decode(x,s::_NLScalarSlot) = x[s.i]
@inline function _nl_decode(x::AbstractVector{T}, s::_NLVectorSlot) where T
    # Keep a real Vector for user methods, without allocating a fresh slice
    # of (possibly nested) dual numbers at every quadrature point. Each
    # worker owns its slots. The AD tag and chunk size are part of T.
    buf = s.buffer
    n = length(s.range)
    if !(buf isa Vector{T}) || length(buf) != n
        buf = Vector{T}(undef, n)
        s.buffer = buf
    end
    return copyto!(buf, 1, x, first(s.range), n)
end
_nl_decode(x,s::_NLFixedSlot) = s.value
struct _NLPointFunction{F,S}
    fun::F
    slots::S
    outdim::Int
end
function (f::_NLPointFunction)(x)
    y = _nonlinear_components(f.fun(map(s -> _nl_decode(x,s),f.slots)...))
    length(y) == f.outdim ||
        throw(DimensionMismatch("Nonlinear response and test operator have different output sizes."))
    return y
end

struct _NLPotentialFunction{F,S}
    fun::F
    slots::S
end

function (f::_NLPotentialFunction)(x)
    value = f.fun(map(s -> _nl_decode(x,s),f.slots)...)
    value isa Real || throw(ArgumentError("Potential density must return a real scalar."))
    return value
end

_nl_slot(a::_NLInput) = length(a.range)==1 ? _NLScalarSlot(first(a.range)) : _NLVectorSlot(a.range, nothing)
# Prepared scalar coefficients (including nodal coordinates) always
# evaluate to Float64. Keep them concrete in specialized point functions.
_nl_slot(::_NonlinearFixed{<:Union{Float64,Dict{Int,Matrix{Float64}},_GLLCoefficient}}) = _NLFixedSlot(0.0)
_nl_slot(::_NonlinearFixed) = _NLFixedSlot{Any}(nothing)

@inline function _nl_update_fixed!(slots, inputs, elem, hgp)
    map(slots, inputs) do slot, arg
        if arg isa _NonlinearFixed
            slot.value = _nonlinear_fixed_at_gp(arg.value, elem, hgp)
        end
        nothing
    end
    return nothing
end

function _nonlinear_gradients!(ws, P, edim, nn, nip, grad)
    edim == 0 && return fill!(ws.∂h, 0)
    return _nl_transform_gradients!(ws.∂h, ws.Jac, grad, nn, nip, Val(P.dim), Val(Int(edim)))
end

# Specialize the small Jacobian algebra once per dimension pair. Gmsh
# stores three reference derivatives per node, including on edges/faces.
function _nl_transform_gradients!(dh, jac, grad, nn, nip, ::Val{D}, ::Val{E}) where {D,E}
    for k in 1:nip
        J = SMatrix{D,E}(view(jac, 1:D, 3k-2:3k-3+E))
        transform = E == D ? inv(J)' : J * inv(J' * J)
        @inbounds for a in 1:nn, i in 1:D
            v = 0.0
            for j in 1:E
                v += transform[i,j] * grad[3a-3+j,k]
            end
            dh[i,(k-1)*nn+a] = v
        end
    end
    return dh
end

function _nonlinear_element_geometry!(ws, P, edim, nn, nip, coordinates, connectivity, offset, grad)
    if edim == 0
        fill!(ws.Jac, 0)
        fill!(ws.jacDet, 1)
    else
        compute_element_geometry!(ws, coordinates, connectivity, offset, nn, nip, P.dim, edim, grad)
    end
    return _nonlinear_gradients!(ws, P, edim, nn, nip, grad)
end

function _nonlinear_geometry_batch!(cache, key, P, nn, coordinates, connectivity, grad, weights)
    batch = get(cache, key, nothing)
    if batch !== nothing && batch.connectivity == connectivity && batch.coordinates == coordinates
        return batch.elements
    end
    edim = key[3]
    nip = length(weights)
    workspace = OperatorWorkspace(P.dim, nn, nip, 1, 1, 1, 1)
    elements = map(1:div(length(connectivity), nn)) do e
        dh = _nonlinear_element_geometry!(workspace, P, edim, nn, nip, coordinates,
                                          connectivity, (e-1)*nn, grad)
        _NonlinearElementGeometry(copy(workspace.Jac), copy(dh), workspace.jacDet .* weights)
    end
    cache[key] = _NonlinearGeometryBatch(coordinates, connectivity, elements)
    return elements
end

function _nonlinear_rule(term,gauss)
    gauss !== :auto && return gauss
    rules = term.test === nothing ? Any[] : Any[t.gauss for t in _side_terms(term.test)]
    for arg in term.response.args
        arg isa _NonlinearArgument || continue
        append!(rules,[t.gauss for t in _side_terms(arg.op)])
    end
    return all(==(first(rules)),rules) ? first(rules) : :full
end

_nl_index(problems,P) = findfirst(q -> q === P, problems)
function _nl_push_problem!(problems,P)
    _nl_index(problems,P) === nothing && push!(problems,P)
    return problems
end

# Use the same node/component CSC addressing as the existing linear path.
function _nl_scatter!(nzval,K,Ke,connectivity,offset,nn,ps,pu)
    for b in 1:nn
        col=(Int(connectivity[offset+b])-1)*pu+1
        first=K.colptr[col]
        last=K.colptr[col+1]-1
        stride=last-first+1
        for a in 1:nn
            row=(Int(connectivity[offset+a])-1)*ps+1
            pos=find_csc_position(K.rowval,first,last,row)
            for cb in 1:pu, ca in 1:ps
                nzval[pos+(cb-1)*stride+ca-1] += Ke[(a-1)*ps+ca,(b-1)*pu+cb]
            end
        end
    end
    return nothing
end

# Resolve the solver context once, before dispatching to the threaded kernel.
# A weak form may already have been built outside the Newton callback.
function _assemble_nonlinear_term(term,dom,weight,gauss,workers,cache,mode=:both)
    f = term.response.fun
    if f isa _SharedLaw && f.automatic && get(task_local_storage(), _SharedLaw, false)
        term = _NonlinearTerm(term.test, _NonlinearResponse(f.fun, term.response.args))
    end
    return _assemble_nonlinear_kernel(term,dom,weight,gauss,workers,cache,mode)
end

# Keep the pointwise products specialized on concrete operator buffers and
# AD outputs. In particular, views of the input and tangent need not escape.
function _nl_gather_inputs!(z, input_matrices, active, iw, base_matrices, elem, hgp, ue)
    for (j,arg) in enumerate(active)
        B=_nonlinear_operator_at_gp!(iw[j],arg.plan,base_matrices,elem,hgp)
        input_matrices[j]=B
        mul!(view(z,arg.range),B,ue[arg.trial])
    end
    return nothing
end

function _nl_accumulate!(Ke, re, tmp, active, input_matrices, test_matrices,
                         test_slots, s, derivative, w, from_potential)
    if Ke !== nothing
        for (j,arg) in enumerate(active)
            mul!(tmp[j],view(derivative,:,arg.range),input_matrices[j])
        end
    end
    for (i_test,a,rows) in test_slots
        Btest = from_potential ? input_matrices[i_test] : test_matrices[i_test]
        if re !== nothing
            response = from_potential ? view(s,rows) : s
            mul!(re[a],transpose(Btest),response,w,1.0)
        end
        Ke === nothing && continue
        for (j,arg) in enumerate(active)
            product = from_potential ? view(tmp[j],rows,:) : tmp[j]
            mul!(Ke[a,arg.trial],transpose(Btest),product,w,1.0)
        end
    end
    return nothing
end

# Each nonlinear term may have several test and trial fields, with different
# component counts but a common reference mesh and integration rule.
function _assemble_nonlinear_kernel(term,dom,weight,gauss,workers,cache,mode)
    want_energy = mode === :energy || mode === :all
    want_r = mode !== :energy && mode !== :tangent
    want_K = mode !== :energy && mode !== :residual
    energies = want_energy ? zeros(workers) : nothing
    from_potential = term.test === nothing
    trials = Problem[]
    fields = _NonlinearField[]
    for arg in term.response.args
        arg isa _NonlinearArgument || continue
        P=arg.field.model
        if _nl_index(trials,P)===nothing
            push!(trials,P); push!(fields,arg.field)
        end
    end
    tests, groups = if from_potential
        trials, Vector{_SideTerm}[]
    else
        _group_side_terms(_side_terms(term.test))
    end
    P=first(tests)
    for Q in vcat(tests,trials)
        Q.name == P.name && Q.dim == P.dim && Q.non == P.non ||
            throw(ArgumentError("Coupled nonlinear operators must use the same reference mesh and dimension."))
        if dom === nothing
            Set(m.phName for m in Q.material) == Set(m.phName for m in P.material) ||
                throw(ArgumentError("Specify Ω or Γ for nonlinear fields with different material groups."))
        end
    end
    gmsh.model.setCurrent(P.name)
    domains=dom===nothing ? [DomainSpec(:Ω,mat.phName) for mat in P.material] : [dom]
    entity_groups = _AssemblyGroup[domain.name => _check_domain_dim(P,domain) for domain in domains]
    spectral = any(Q -> Q.basis === :spectral, tests) || any(Q -> Q.basis === :spectral, trials)
    rule = _weakform_quadrature(_nonlinear_rule(term, gauss), spectral)
    blocks=want_K ? [_assembly_pattern(cache,Q,S,dom,entity_groups) for S in tests,Q in trials] : nothing
    values=want_K ? [[i==1 ? K.nzval : zeros(length(K.nzval)) for i in 1:workers] for K in blocks] : nothing
    residuals=want_r ? [[zeros(ndofs(S)) for _ in 1:workers] for S in tests] : nothing
    coordinates=dense_node_coordinates(P)
    geometry_cache = cache === nothing ? nothing : cache.geometry

    for (domain, (_, dimTags)) in zip(domains, entity_groups)
        bases=Tuple{Problem,AbstractOp}[]
        testplans=[_prepare_nonlinear_operator(g,S,domain,bases) for (S,g) in zip(tests,groups)]
        ninput=0
        inputs=map(term.response.args) do arg
            if arg isa _NonlinearArgument
                Q=arg.field.model
                plan=_prepare_nonlinear_operator(_side_terms(arg.op),Q,domain,bases;input=true)
                range=ninput+1:ninput+plan.outdim
                ninput+=plan.outdim
                return _NLInput(plan,_nl_index(trials,Q),range)
            else
                return _NonlinearFixed(_prepare_coefficient(arg,domain))
            end
        end
        # Keep the original tuple for the point law, but iterate only over
        # operators in the matrix products, using a homogeneous container.
        active = _NLInput[arg for arg in inputs if arg isa _NLInput]
        nvars = ninput::Int
        nout, test_slots = if from_potential
            # Each operator supplies its own test matrix and Hessian rows.
            nvars, [(i, arg.trial, arg.range) for (i,arg) in enumerate(active)]
        else
            outdim = first(testplans).outdim
            all(t -> t.outdim == outdim,testplans) ||
                throw(DimensionMismatch("Nonlinear test groups must have the same output size."))
            outdim, [(i, i, 1:outdim) for i in eachindex(tests)]
        end
        W=weight===nothing ? nothing : _prepare_coefficient(weight,domain)
        for (edim,etag) in dimTags
            types,tags,connectivity=gmsh.model.mesh.getElements(edim,etag)
            for i in eachindex(types)
                et=types[i]
                _,_,order,nn_raw,_,_=gmsh.model.mesh.getElementProperties(et)
                nn=Int(nn_raw)
                points, weights, quadrature = _weakform_integration_points(et, order, rule)
                nip=length(weights)
                _,basis,_=gmsh.model.mesh.getBasisFunctions(et,points,"Lagrange")
                _,gradbasis,_=gmsh.model.mesh.getBasisFunctions(et,points,"GradLagrange")
                h = _quadrature_basis(reshape(basis,:,nip), quadrature)
                grad=reshape(gradbasis,:,nip)
                # Populate the cache on the calling thread. Workers only read it.
                geometry = if geometry_cache === nothing
                    nothing
                else
                    key = (P.name, P.dim, Int(edim), Int(etag), Int(et), quadrature)
                    _nonlinear_geometry_batch!(geometry_cache, key, P, nn, coordinates,
                                               connectivity[i], grad, weights)
                end
                _run_workers(workers) do worker
                    ws = geometry === nothing ? OperatorWorkspace(P.dim,nn,nip,1,1,1,1) : nothing
                    base_matrices=[zeros(op_outdim(op,Q),nn*Q.pdim) for (Q,op) in bases]
                    tw=[_nl_operator_workspace(t,nn) for t in testplans]
                    iw=[_nl_operator_workspace(a.plan,nn) for a in active]
                    tmp=want_K ? [zeros(nout,nn*a.plan.pdim) for a in active] : nothing
                    input_matrices=Vector{Matrix{Float64}}(undef,length(active))
                    test_matrices=Vector{Matrix{Float64}}(undef,length(testplans))
                    re=want_r ? [zeros(nn*S.pdim) for S in tests] : nothing
                    Ke=want_K ? [zeros(nn*S.pdim,nn*Q.pdim) for S in tests,Q in trials] : nothing
                    energy=0.0
                    ue=[zeros(nn*Q.pdim) for Q in trials]
                    z=zeros(nvars)
                    slots=map(_nl_slot,inputs)
                    pointfun = from_potential ? _NLPotentialFunction(term.response.fun,slots) :
                               _NLPointFunction(term.response.fun,slots,nout)
                    ad=nothing
                    for e in _worker_range(length(tags[i]),workers,worker)
                        elem=tags[i][e]
                        offset=(e-1)*nn
                        for (j,Q) in enumerate(trials), a in 1:nn, c in 1:Q.pdim
                            ue[j][(a-1)*Q.pdim+c]=fields[j].a[(Int(connectivity[i][offset+a])-1)*Q.pdim+c,1]
                        end
                        if geometry === nothing
                            dh = _nonlinear_element_geometry!(ws, P, edim, nn, nip, coordinates,
                                                              connectivity[i], offset, grad)
                            ws.jacDet .*= weights
                            jac, integration_weights = ws.Jac, ws.jacDet
                        else
                            element_geometry = geometry[e]
                            dh, jac = element_geometry.gradients, element_geometry.jacobians
                            integration_weights = element_geometry.integration_weights
                        end
                        want_r && foreach(v -> fill!(v,0),re)
                        want_K && foreach(v -> fill!(v,0),Ke)
                        for k in 1:nip
                            hgp=view(h,:,k)
                            _nl_base_matrices!(base_matrices,bases,k,h,dh,nn,jac)
                            for j in eachindex(testplans)
                                test_matrices[j]=_nonlinear_operator_at_gp!(tw[j],testplans[j],base_matrices,elem,hgp)
                            end
                            _nl_gather_inputs!(z, input_matrices, active, iw, base_matrices, elem, hgp, ue)
                            _nl_update_fixed!(slots,inputs,elem,hgp)
                            wcoef=W===nothing ? 1.0 : _eval_coefficient_at_gp(W,elem,hgp)
                            wcoef isa Number || throw(ArgumentError("Nonlinear weight must be scalar."))
                            w = integration_weights[k]*wcoef
                            if mode === :energy
                                energy += w*pointfun(z)
                                continue
                            elseif want_K
                                ad === nothing && (ad = _nonlinear_ad_workspace(pointfun,z))
                                if want_energy
                                    density,s,derivative = _potential_variations!(ad,pointfun,z)
                                    energy += w*(density::Float64)
                                else
                                    s,derivative = _nonlinear_value_jacobian!(ad,pointfun,z)
                                end
                            else
                                ad === nothing && (ad = _potential_gradient_workspace(pointfun,z))
                                s = _potential_gradient!(ad,pointfun,z)
                            end
                            _nl_accumulate!(Ke, re, tmp, active, input_matrices, test_matrices,
                                            test_slots, s, want_K ? derivative : nothing, w, from_potential)
                        end
                        if want_r
                            for (a,S) in enumerate(tests), n in 1:nn, c in 1:S.pdim
                                row=(Int(connectivity[i][offset+n])-1)*S.pdim+c
                                residuals[a][worker][row]+=re[a][(n-1)*S.pdim+c]
                            end
                        end
                        if want_K
                            for (a,S) in enumerate(tests),(b,Q) in enumerate(trials)
                                _nl_scatter!(values[a,b][worker],blocks[a,b],Ke[a,b],
                                    connectivity[i],offset,nn,S.pdim,Q.pdim)
                            end
                        end
                    end
                    want_energy && (energies[worker] += energy)
                end
            end
        end
    end
    if want_K
        for j in eachindex(blocks)
            reduce_csc_buffers!(blocks[j].nzval,values[j],workers)
            dropzeros!(blocks[j])
        end
    end
    residual = want_r ? [reduce(+,r) for r in residuals] : nothing
    return tests,trials,residual,blocks,want_energy ? sum(energies) : 0.0
end

# The states of different fields are independent; repeating an argument for
# the same Problem must refer to the identical current solution.
function _nl_register_state!(states,order,u)
    u isa _NonlinearField || throw(ArgumentError("at must contain nodal solution fields."))
    isNodal(u) && u.nsteps==1 && size(u.a)==(ndofs(u.model),1) ||
        throw(ArgumentError("Nonlinear states must be single-step nodal fields."))
    P=u.model
    haskey(states,P) && states[P] !== u &&
        throw(ArgumentError("All nonlinear arguments for one Problem must use the same nodal solution field."))
    states[P]=u
    _nl_push_problem!(order,P)
end
_nl_add_residual!(rs,P,v) = (get!(()->zeros(ndofs(P)),rs,P) .+= v)
function _nl_add_block!(ks,Ps,Pu,K)
    key=(Ps,Pu)
    ks[key]=haskey(ks,key) ? ks[key]+K : K
end
function _nl_field(P,r,states)
    if haskey(states,P)
        u=states[P]
        return typeof(u)([],reshape(r,:,1),[0],[],1,u.type,P)
    end
    FT = P.pdim == 1 ? ScalarField : P.pdim in (2,3) ? VectorField : TensorField
    kind = P.pdim == 1 ? :scalar : P.pdim == 2 ? :v2D : P.pdim == 3 ? :v3D : :tensor
    return FT([],reshape(r,:,1),[0],[],1,kind,P)
end

function _nl_state(states,P)
    haskey(states,P) || throw(ArgumentError("Missing current field for a linear trial operator; supply it through at=(u,p,...) or a Nonlinear argument."))
    return vec(states[P].a)
end

# A linear term is a known residual contribution. A bilinear term contributes
# the action of its assembled block on the current state as well as that block.
function _nl_add_linear!(rs,ks,order,states,A)
    if A isa SystemMatrix
        if A.problems===nothing
            Ps,Pu=A.test_model,A.model
            _nl_push_problem!(order,Ps)
            _nl_add_residual!(rs,Ps,A.A*_nl_state(states,Pu))
            _nl_add_block!(ks,Ps,Pu,A.A)
        else
            for (i,Ps) in enumerate(A.problems)
                _nl_push_problem!(order,Ps)
                rows=A.offsets[i]+1:A.offsets[i]+ndofs(Ps)
                for (j,Pu) in enumerate(A.problems)
                    cols=A.offsets[j]+1:A.offsets[j]+ndofs(Pu)
                    B=A.A[rows,cols]
                    _nl_add_residual!(rs,Ps,B*_nl_state(states,Pu))
                    _nl_add_block!(ks,Ps,Pu,B)
                end
            end
        end
    elseif A isa _NonlinearField
        _nl_push_problem!(order,A.model)
        _nl_add_residual!(rs,A.model,vec(A.a))
    elseif A isa SystemVector
        if A.problems===nothing
            _nl_push_problem!(order,A.model)
            _nl_add_residual!(rs,A.model,vec(A.a))
        else
            for (i,P) in enumerate(A.problems)
                _nl_push_problem!(order,P)
                _nl_add_residual!(rs,P,view(A.a,A.offsets[i]+1:A.offsets[i]+ndofs(P),1))
            end
        end
    else
        throw(ArgumentError("Unsupported linear contribution in nonlinear weak form: $(typeof(A))."))
    end
end

"""
    ∫(expr::_NonlinearExpr; Ω=nothing, Γ=nothing, weight=nothing,
      gauss=:auto, threads=:auto, at=nothing, cache=nothing)

Assemble the residual and consistent tangent of a nonlinear weak form.
A single field returns a nodal field and a `SystemMatrix`; coupled fields
return a `SystemVector` and block `SystemMatrix`, in first test-field order
followed by any trial-only fields. Several current fields on a common mesh
can be arguments of a response. Repeated arguments for a Problem must refer
to the same solution. Add/subtract nonlinear, bilinear and linear terms:
bilinear terms contribute `K*u` to the residual and `K` to the tangent,
linear terms contribute only the signed load. Supply `at=(u,p,...)` if a
linear trial field is absent from the nonlinear response arguments.

Each nonlinear term uses one common quadrature rule for its operators.
`:auto` uses GLL for unannotated spectral terms and full Gauss for other
unannotated terms. Matching operator annotations choose their shared rule;
conflicting annotations use full Gauss. Explicit `gauss` overrides this
choice. ContactGap linearization is unsupported. An optional `AssemblyCache()` (also named `NonlinearAssemblyCache()`)
reuses CSC patterns between linear and nonlinear integrations and reference
element geometry and gradients for each quadrature rule in nonlinear terms.
Use `AssemblyCache(; geometry=false)` to cache only CSC patterns. Pass the
same object explicitly with `cache=c1`; omit it to disable reuse. Discard or
empty it after remeshing.

The caller manages convergence, load increments and boundary conditions;
use the ordinary `solveField(K, f-r)` for the Newton correction.
"""
function ∫(expr::_NonlinearExpr; Ω=nothing,Γ=nothing,weight=nothing,
           gauss=:auto,threads=:auto,at=nothing,
           cache::Union{Nothing,AssemblyCache}=nothing)
    Base.get_extension(@__MODULE__,:LowLevelFEMForwardDiffExt)===nothing &&
        error("Nonlinear tangent assembly requires `using ForwardDiff`.")
    entries=_nonlinear_terms!(Tuple{Any,Any}[],expr,weight)
    states=IdDict{Problem,_NonlinearField}()
    stateorder=Problem[]
    for (term,_) in entries
        term isa _NonlinearTerm || continue
        for arg in term.response.args
            arg isa _NonlinearArgument && _nl_register_state!(states,stateorder,arg.field)
        end
    end
    if at!==nothing
        for u in (at isa _NonlinearField ? (at,) : at)
            _nl_register_state!(states,stateorder,u)
        end
    end
    dom=_domain_spec(;Ω,Γ)
    workers=resolve_num_threads(threads)
    rs=IdDict{Problem,Vector{Float64}}()
    ks=Dict{Tuple{Problem,Problem},SparseMatrixCSC{Float64,Int}}()
    order=Problem[]
    for (term,w) in entries
        if term isa _NonlinearTerm
            tests,trials,residual,blocks,_=_assemble_nonlinear_term(term,dom,w,gauss,workers,cache)
            for (i,Ps) in enumerate(tests)
                _nl_push_problem!(order,Ps)
                _nl_add_residual!(rs,Ps,residual[i])
                for (j,Pu) in enumerate(trials)
                    _nl_add_block!(ks,Ps,Pu,blocks[i,j])
                end
            end
        else
            A=∫(term;Ω,Γ,weight=w,gauss,threads,cache=cache)
            _nl_add_linear!(rs,ks,order,states,A)
        end
    end
    for P in stateorder
        _nl_push_problem!(order,P)
    end
    firstP=first(order)
    all(P -> P.name == firstP.name && P.dim == firstP.dim && P.non == firstP.non,order) ||
        throw(ArgumentError("Coupled nonlinear forms must use a common reference mesh and dimension."))
    residual=[_nl_field(P,get!(()->zeros(ndofs(P)),rs,P),states) for P in order]
    blocks=[SystemMatrix(get(()->spzeros(ndofs(Ps),ndofs(Pu)),ks,(Ps,Pu)),Pu,Ps)
            for Ps in order,Pu in order]
    return length(order)==1 ? (only(residual),only(blocks)) :
                               (SystemVector(residual),SystemMatrix(blocks))
end

# The usual Newton syntax f-r also applies to a multifield right-hand side.
function _nl_check_vectors(a::SystemVector,b::SystemVector)
    a.model === b.model && a.offsets == b.offsets && size(a.a)==size(b.a) &&
        ((a.problems===nothing && b.problems===nothing) ||
         (a.problems!==nothing && b.problems!==nothing &&
          length(a.problems)==length(b.problems) &&
          all(i -> a.problems[i]===b.problems[i],eachindex(a.problems)))) ||
        throw(ArgumentError("SystemVector field ordering or dimensions differ."))
end
function +(a::SystemVector,b::SystemVector)
    _nl_check_vectors(a,b)
    return SystemVector(a.a+b.a,a.model,a.problems,a.offsets)
end
function -(a::SystemVector,b::SystemVector)
    _nl_check_vectors(a,b)
    return SystemVector(a.a-b.a,a.model,a.problems,a.offsets)
end
-(a::SystemVector) = SystemVector(-a.a,a.model,a.problems,a.offsets)
*(c::Real,a::SystemVector) = SystemVector(c*a.a,a.model,a.problems,a.offsets)
*(a::SystemVector,c::Real) = c*a
