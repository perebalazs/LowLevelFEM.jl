###############################################################################
#                                                                             #
#                      Scalar fields operations                               #
#                                                                             #
###############################################################################

import Base.*
import Base./
import Base.+
import Base.-
import Base.^
import Base.log
import Base.sqrt
import Base.cbrt
import Base.abs
import Base.adjoint
import Base.zero
export mapScalarField, mapEigenValues
using StaticArrays

"""
    *(A::ScalarField, B::ScalarField)

Performs element-wise multiplication of two `ScalarField` objects on the same set of elements.

Returns: `ScalarField`

# Examples
```julia
C = A * B
```
"""
function *(A::ScalarField, B::ScalarField)
    A, B = _pointwise_elements(A, B)

    A.nsteps == B.nsteps || error("*(ScalarField, ScalarField): nsteps mismatch")
    nsteps = A.nsteps

    # elem → index gyorsleképezés
    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    # közös elemek
    sec = intersect(A.numElem, B.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    @inbounds @views for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = size(AAi, 1)
        nB = size(BBi, 1)
        nA == nB || error(
            "*(ScalarField, ScalarField): incompatible local sizes on element $e: " *
            "A rows=$nA, B rows=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n = nA
        @views C[ii] = AAi[1:n, :] .* BBi[1:n, :]
        num[ii] = e
    end

    return ScalarField(C, [;;], A.t, num, nsteps, :scalar, A.model, :field, A.sampling)
end
#=
function *(AA::ScalarField, BB::ScalarField)
    if isNodal(AA)
        A = nodesToElements(AA)
    else
        A = AA
    end
    if isNodal(BB)
        B = nodesToElements(BB)
    else
        B = BB
    end
    sz = 0
    if A.nsteps != B.nsteps
        error("*(ScalarField, ScalarField): nsteps od A and B are not equal ($(A.nsteps) != $(B.nsteps)")
    end
    nsteps = B.nsteps
    sec = intersect(B.numElem, A.numElem)
    indS = []
    indT = []
    sizehint!(indS, length(sec))
    sizehint!(indT, length(sec))
    @inbounds for i in sec
        append!(indS, findall(j -> j == i, A.numElem))
        append!(indT, findall(j -> j == i, B.numElem))
    end
    C = []
    num = []
    sizehint!(C, length(sec))
    sizehint!(num, length(sec))
    D = []
    @inbounds for i in eachindex(sec)
        n = length(B.A[i])
        D = zeros(n, nsteps)
        if n != sz
            #D = zeros(n, nsteps)
            sz = n
        end
        @inbounds for j in 1:n
            @inbounds for k in 1:nsteps
                D[j, k] = A.A[indS[i]][j, k] * B.A[indT[i]][j, k]
            end
        end
        append!(num, sec[i])
        push!(C, D)
    end
    a = [;;]
    return ScalarField(C, a, A.t, num, A.nsteps, :scalar, A.model)
end
=#

"""
    /(A::ScalarField, B::ScalarField)

Performs element-wise division of two `ScalarField` objects on the same set of elements.

Returns: `ScalarField`

# Examples
```julia
C = A / B
```
"""
function /(AA::ScalarField, BB::ScalarField)
    A, B = _pointwise_elements(AA, BB)

    A.nsteps == B.nsteps || error("/(ScalarField, ScalarField): nsteps od A and B are not equal ($(A.nsteps) != $(B.nsteps))")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(A.numElem, B.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = size(AAi, 1)
        nB = size(BBi, 1)
        nA == nB || error(
            "/(ScalarField, ScalarField): incompatible local sizes on element $e: " *
            "A rows=$nA, B rows=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n = nA
        @views C[ii] = AAi[1:n, :] ./ BBi[1:n, :]
        num[ii] = e
    end

    return ScalarField(C, [;;], A.t, num, A.nsteps, :scalar, A.model, :field, A.sampling)
end

"""
    +(A::ScalarField, B::ScalarField)

Performs element-wise addition of two `ScalarField` objects on the same set of elements.

Returns: `ScalarField`

# Examples
```julia
C = A + B
```
"""
function +(A::ScalarField, B::ScalarField)
    if A.sampling === :gll || B.sampling === :gll
        A, B = _pointwise_elements(A, B)
    end
    if isElementwise(A) && isElementwise(B)
        if A.type == B.type
            A.nsteps == B.nsteps || error("+(A::ScalarField, B::ScalarField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")

            a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
            b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

            #sec = intersect(A.numElem, B.numElem)
            #dif1 = setdiff(A.numElem, B.numElem)
            #dif2 = setdiff(B.numElem, A.numElem)
            nums = vcat(A.numElem, setdiff(B.numElem, A.numElem))

            #total = length(sec) + length(dif1) + length(dif2)
            #C = Vector{Matrix{Float64}}(undef, total)
            C = Vector{Matrix{Float64}}(undef, length(nums))
            #num = Vector{Int}(undef, total)

            for (pos, e) in enumerate(nums)
                ia = get(a_index, e, nothing)
                ib = get(b_index, e, nothing)

                if ia !== nothing && ib !== nothing
                    C[pos] = A.A[ia] .+ B.A[ib]
                elseif ia !== nothing
                    C[pos] = copy(A.A[ia])
                else
                    C[pos] = copy(B.A[ib])
                end
            end

            return ScalarField(C, [;;], A.t, nums, A.nsteps, A.type, A.model, :field, A.sampling)
            #=
            pos = 1

            @inbounds for e in sec
                ia = a_index[e]
                ib = b_index[e]
                C[pos] = A.A[ia] .+ B.A[ib]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif1
                ia = a_index[e]
                C[pos] = A.A[ia]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif2
                ib = b_index[e]
                C[pos] = B.A[ib]
                num[pos] = e
                pos += 1
            end

            return ScalarField(C, [;;], A.t, num, A.nsteps, A.type, A.model)
            =#
        else
            error("+(A::ScalarField, B::ScalarField): ScalarField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    elseif isNodal(A) && isNodal(B)
        if A.type == B.type
            return ScalarField([], A.a + B.a, A.t, [], A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("+(A::ScalarField, B::ScalarField): ScalarField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    else
        error("+(ScalarField, ScalarField): nodal + elementwise")
    end
end

"""
    -(A::ScalarField, B::ScalarField)

Performs element-wise subtraction of two `ScalarField` objects on the same set of elements.

Returns: `ScalarField`

# Examples
```julia
C = A - B
```
"""
function -(A::ScalarField, B::ScalarField)
    if A.sampling === :gll || B.sampling === :gll
        A, B = _pointwise_elements(A, B)
    end
    if isElementwise(A) && isElementwise(B)
        if A.type == B.type
            A.nsteps == B.nsteps || error("-(A::ScalarField, B::ScalarField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")

            a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
            b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

            sec = intersect(A.numElem, B.numElem)
            dif1 = setdiff(A.numElem, B.numElem)
            dif2 = setdiff(B.numElem, A.numElem)

            total = length(sec) + length(dif1) + length(dif2)
            C = Vector{Matrix{Float64}}(undef, total)
            num = Vector{Int}(undef, total)

            pos = 1

            @inbounds for e in sec
                ia = a_index[e]
                ib = b_index[e]
                C[pos] = A.A[ia] .- B.A[ib]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif1
                ia = a_index[e]
                C[pos] = A.sampling === :gll ? copy(A.A[ia]) : A.A[ia]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif2
                ib = b_index[e]
                C[pos] = -B.A[ib]
                num[pos] = e
                pos += 1
            end

            return ScalarField(C, [;;], A.t, num, A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("-(A::ScalarField, B::ScalarField): ScalarField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    elseif length(A.a) != 0 && length(B.a) != 0
        if A.type == B.type
            return ScalarField([], A.a - B.a, A.t, [], A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("-(A::ScalarField, B::ScalarField): ScalarField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    else
        error("-(ScalarField, ScalarField): internal error")
    end
end

"""
    -(A::ScalarField)

Negate scalar values on the field's element support. Nodal data are converted
to element-wise values; all columns are retained.
"""
function -(A::ScalarField)
    return A * (-1)
end

"""
    *(A::ScalarField, b::Number)

Performs multiplication of a ScalarField objects and a Number.

Return: ScalarField

# Examples
```julia
C = A * 2.0
```
"""
function *(A::ScalarField, b::Number)
    if isElementwise(A)
        n = length(A.A)
        C = Vector{Matrix{Float64}}(undef, n)
        @inbounds for i in 1:n
            C[i] = A.A[i] .* b
        end
        return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, A.kind, A.sampling)
    else
        return ScalarField(A.A, A.a * b, A.t, A.numElem, A.nsteps, A.type, A.model, A.kind, A.sampling)
    end
end

"""
    *(b::Number, A::ScalarField)

Performs multiplication of a ScalarField objects and a Number.

Return: ScalarField

# Examples
```julia
C = 2.0 * A
```
"""
function *(b::Number, A::ScalarField)
    return A * b
end

"""
    /(A::ScalarField, b::Number)

Elementwise division of a scalar field by a constant.

Each element-wise matrix of the scalar field is divided by the scalar `b`.
If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the elementwise divided values.
"""
function /(AA::ScalarField, b::Number)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = A.A[i] ./ b
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, A.kind, A.sampling)
end

"""
    /(b::Number, A::ScalarField)

Elementwise division of a constant by a scalar field.

Each element-wise matrix of the scalar field is used as the divisor of the
constant `b`, i.e. `b ./ A`.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the elementwise divided values.
"""
function /(b::Number, AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = b ./ A.A[i]
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    log(A::ScalarField)

Elementwise natural logarithm of a scalar field.

Applies the natural logarithm to each entry of every element-wise matrix
of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the elementwise logarithmic values.
"""
function log(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = log.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    sqrt(A::ScalarField)

Elementwise square root of a scalar field.

Applies the square root to each entry of every element-wise matrix
of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the elementwise square-rooted values.
"""
function sqrt(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = sqrt.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    cbrt(A::ScalarField)

Elementwise cubic root of a scalar field.

Applies the cubic root to each entry of every element-wise matrix
of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the elementwise cubic-rooted values.
"""
function cbrt(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = cbrt.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    abs(A::ScalarField)

Elementwise absolute value of a scalar field.

Applies the absolute value to each entry of every element-wise matrix
of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the elementwise absolute values.
"""
function abs(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = abs.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    +(A::ScalarField, b::Number)

Add a constant offset to a scalar field.

The scalar `b` is added elementwise to each entry of every element-wise
matrix of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the shifted values.
"""
function +(AA::ScalarField, b::Number)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = A.A[i] .+ b
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    -(A::ScalarField, b::Number)

Subtract a constant offset from a scalar field.

The scalar `b` is subtracted elementwise from each entry of every element-wise
matrix of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the shifted values.
"""
function -(AA::ScalarField, b::Number)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = A.A[i] .- b
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    +(b::Number, A::ScalarField)

Add a constant offset to a scalar field.

The scalar `b` is added elementwise to each entry of every element-wise
matrix of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the shifted values.
"""
function +(b::Number, AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = b .+ A.A[i]
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    -(b::Number, A::ScalarField)

Subtract a constant offset from a scalar field.

The scalar `b` is subtracted elementwise from each entry of every element-wise
matrix of the scalar field.

If the field is nodal, it is first converted to elementwise form.

# Returns
- A new `ScalarField` containing the shifted values.
"""
function -(b::Number, AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = b .- A.A[i]
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    mapScalarField(f, A::ScalarField)

Apply a function elementwise to a scalar field.

The function `f` is applied to each element-wise matrix of the scalar field.
If the field is nodal, it is first converted to elementwise form.

This is a low-level helper used to implement elementwise scalar-field
operations such as `abs`, `+`, `-`, `log`, `sqrt`, etc.

# Returns
- A new `ScalarField` containing the transformed values.
"""
@inline function mapScalarField(f::F, AA::ScalarField) where {F}
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = f.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    mapScalarField(f, a::ScalarField, b::ScalarField, fields::ScalarField...)

Apply `f` to corresponding scalar samples on the common element support.
GLL fields use their stored values. Nodal arguments are sampled in the same
layout, and elementwise arguments must agree on layout and time columns.
"""
function mapScalarField(f, a::ScalarField, b::ScalarField, fields::ScalarField...)
    operands = (a, b, fields...)
    sampling = _component_sampling(operands, a)
    if all(isNodal, operands) && any(x -> x.model.basis === :spectral, operands)
        sampling = :gll
    end
    args = map(x -> _pointwise_element(x, sampling), operands)
    ref = first(args)
    for x in args
        _check_field_sampling(ref, x)
        ref.model.name == x.model.name && ref.t == x.t && ref.nsteps == x.nsteps ||
            throw(ArgumentError("mapScalarField: fields must use the same mesh and time columns."))
    end
    tags = intersect(map(x -> x.numElem, args)...)
    index = map(x -> Dict(tag => i for (i,tag) in enumerate(x.numElem)), args)
    blocks = map(tags) do tag
        values = map((x, i) -> x.A[i[tag]], args, index)
        all(v -> size(v) == size(first(values)), values) ||
            throw(DimensionMismatch("mapScalarField: incompatible sample block sizes on element $tag."))
        broadcast(f, values...)
    end
    return ScalarField(blocks, [;;], ref.t, tags, ref.nsteps, :scalar, ref.model, :field, sampling)
end

"""
    adjoint(f::ScalarField)

Return the scalar field unchanged. This real-valued field adjoint is an
algebraic convention and does not transpose its storage matrix.
"""
adjoint(f::ScalarField) = f

"""
    zero(a::ScalarField)

Return an element-wise zero field on `a`'s support and columns, using
[`mapScalarField`](@ref).
"""
zero(a::ScalarField) = mapScalarField(x->0, a)

"""
    ^(a::ScalarField, b::Number)

Raise each scalar field value to `b`, returning element-wise data. Real-valued
storage requires the chosen power to be defined as a real value.
"""
function ^(a::ScalarField, b::Number)
    return mapScalarField((x)->x^b, a)
end

#=
function /(AA::ScalarField, b::Number)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = A.A[i] ./ b
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function /(b::Number, AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = b ./ A.A[i]
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function log(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = log.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function sqrt(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = sqrt.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function cbrt(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = cbrt.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function abs(AA::ScalarField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = abs.(A.A[i])
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function +(AA::ScalarField, b::Number)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = A.A[i] .+ b
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

function -(AA::ScalarField, b::Number)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = A.A[i] .- b
    end
    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model)
end

@inline function mapScalarField(f::F, AA::ScalarField) where {F}
    A = isNodal(AA) ? nodesToElements(AA) : AA
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    @inbounds for i in 1:n
        C[i] = f(A.A[i])
    end
    return ScalarField(C, [:,], A.t, A.numElem, A.nsteps, A.type, A.model)
end
=#

###############################################################################
#                                                                             #
#                      Vector fields operations                               #
#                                                                             #
###############################################################################

#import LinearAlgebra: dot
import LinearAlgebra.dot
import LinearAlgebra.⋅
import LinearAlgebra.×
import Base.∘
import LinearAlgebra.norm
import LinearAlgebra.diagm

"""
    *(A::ScalarField, B::VectorField)

Scales a `VectorField` by a `ScalarField` element-wise on matching elements.

Returns: `VectorField`

# Examples
```julia
v2 = s .* v  # equivalent to s * v
```
"""
function *(AA::ScalarField, BB::VectorField)
    A, B = _pointwise_elements(AA, BB)

    B.type == :v3D || error("*(AA::ScalarField, BB::VectorField): Vector field must be 3 dimansional.")
    if A.nsteps != B.nsteps || A.nsteps != 1
        error("*(AA::ScalarField, BB::VectorField): Number of nsteps in AA must be one or equal to BB.nsteps.")
    end

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps
    a_has_single_step = (A.nsteps == 1)

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = size(AAi, 1)
        nB = fld(size(BBi, 1), 3)
        nA == nB || error(
            "*(ScalarField, VectorField): incompatible local block counts on element $e: " *
            "scalar rows=$nA, vector blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n_nodes = nA
        rows = 3n_nodes

        result = Matrix{Float64}(undef, rows, nsteps)

        if n_nodes > 0
            @inbounds @views for j in 1:n_nodes
                dest = result[3*j-2:3*j, :]
                src = BBi[3*j-2:3*j, :]
                if a_has_single_step
                    dest .= src .* AAi[j, 1]
                else
                    dest .= src .* AAi[j, :]
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return VectorField(C, [;;], B.t, num, B.nsteps, B.type, B.model, :field, B.sampling)
end

"""
    *(B::VectorField, A::ScalarField)

Scales a `VectorField` by a `ScalarField` element-wise on matching elements.

Returns: `VectorField`
"""
function *(BB::VectorField, AA::ScalarField)
    return AA * BB
end

"""
    /(B::VectorField, A::ScalarField)

Divides a `VectorField` by a `ScalarField` element-wise on matching elements.

Returns: `VectorField`
"""
function /(BB::VectorField, AA::ScalarField)
    A, B = _pointwise_elements(AA, BB)

    B.type == :v3D || error("/(BB::VectorField, AA::ScalarField): Vector field must be 3 dimansional.")
    if A.nsteps != B.nsteps || A.nsteps != 1
        error("/(BB::VectorField, AA::ScalarField): Number of nsteps in AA must be one or equal to BB.nsteps.")
    end

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps
    a_has_single_step = (A.nsteps == 1)

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = size(AAi, 1)
        nB = fld(size(BBi, 1), 3)
        nA == nB || error(
            "/(VectorField, ScalarField): incompatible local block counts on element $e: " *
            "scalar rows=$nA, vector blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n_nodes = nA
        rows = 3n_nodes

        result = Matrix{Float64}(undef, rows, nsteps)

        if n_nodes > 0
            @inbounds @views for j in 1:n_nodes
                dest = result[3*j-2:3*j, :]
                src = BBi[3*j-2:3*j, :]
                if a_has_single_step
                    dest .= src ./ AAi[j, 1]
                else
                    dest .= src ./ AAi[j, :]
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return VectorField(C, [;;], B.t, num, B.nsteps, BB.type, B.model, :field, B.sampling)
end

"""
    +(A::VectorField, B::VectorField)

Add compatible vector fields. Element-wise addition matches element tags,
adding on the shared support and retaining singly present elements. Field
layout and column counts must agree. The nodal path requires compatible nodal
DOF dimensions.
"""
function +(A::VectorField, B::VectorField)
    if A.sampling === :gll || B.sampling === :gll
        A, B = _pointwise_elements(A, B)
    end
    if isElementwise(A) && isElementwise(B)
        if A.type == B.type
            #if length(A.A) != length(B.A)
            #    error("+(A::VectorField, B::VectorField): size of A=$(length(A.A)) != size of B=$(length(B.A))")
            #end
            nsteps = A.nsteps
            nsteps2 = B.nsteps
            if nsteps != nsteps2
                error("+(A::VectorField, B::VectorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")
            end
            a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
            b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

            sec = intersect(A.numElem, B.numElem)
            dif1 = setdiff(A.numElem, B.numElem)
            dif2 = setdiff(B.numElem, A.numElem)

            total = length(sec) + length(dif1) + length(dif2)
            C = Vector{Matrix{Float64}}(undef, total)
            num = Vector{Int}(undef, total)

            pos = 1

            @inbounds for e in sec
                ia = a_index[e]
                ib = b_index[e]
                C[pos] = A.A[ia] .+ B.A[ib]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif1
                ia = a_index[e]
                C[pos] = A.sampling === :gll ? copy(A.A[ia]) : A.A[ia]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif2
                ib = b_index[e]
                C[pos] = B.sampling === :gll ? copy(B.A[ib]) : B.A[ib]
                num[pos] = e
                pos += 1
            end

            return VectorField(C, [;;], A.t, num, A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("+(A::VectorField, B::VectorField): VectorField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    elseif length(A.a) != 0 && length(B.a) != 0
        if A.type == B.type
            return VectorField([], A.a + B.a, A.t, [], A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("+(A::VectorField, B::VectorField): VectorField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    else
        error("+(VectorField, VectorField): internal error")
    end
end

"""
    -(A::VectorField, B::VectorField)

Subtract compatible vector fields with the support/layout rules of vector
addition, retaining the appropriate sign on elements present only in `B`.
"""
function -(A::VectorField, B::VectorField)
    if A.sampling === :gll || B.sampling === :gll
        A, B = _pointwise_elements(A, B)
    end
    if isElementwise(A) && isElementwise(B)
        if A.type == B.type
            #if length(A.A) != length(B.A)
            #    error("+(A::VectorField, B::VectorField): size of A=$(length(A.A)) != size of B=$(length(B.A))")
            #end
            nsteps = A.nsteps
            nsteps2 = B.nsteps
            if nsteps != nsteps2
                error("-(A::VectorField, B::VectorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")
            end
            a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
            b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

            sec = intersect(A.numElem, B.numElem)
            dif1 = setdiff(A.numElem, B.numElem)
            dif2 = setdiff(B.numElem, A.numElem)

            total = length(sec) + length(dif1) + length(dif2)
            C = Vector{Matrix{Float64}}(undef, total)
            num = Vector{Int}(undef, total)

            pos = 1

            @inbounds for e in sec
                ia = a_index[e]
                ib = b_index[e]
                C[pos] = A.A[ia] .- B.A[ib]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif1
                ia = a_index[e]
                C[pos] = A.sampling === :gll ? copy(A.A[ia]) : A.A[ia]
                num[pos] = e
                pos += 1
            end

            @inbounds for e in dif2
                ib = b_index[e]
                C[pos] = -B.A[ib]
                num[pos] = e
                pos += 1
            end

            return VectorField(C, [;;], A.t, num, A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("-(A::VectorField, B::VectorField): VectorField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    elseif length(A.a) != 0 && length(B.a) != 0
        if A.type == B.type
            return VectorField([], A.a - B.a, A.t, [], A.nsteps, A.type, A.model, :field, A.sampling)
        else
            error("-(A::VectorField, B::VectorField): VectorField type ($(A.type) and $(B.type)) is not yet implemented.")
        end
    else
        error("-(VectorField, VectorField): internal error")
    end
end

"""
    -(A::VectorField)

Return the vector field scaled by `-1`, preserving its representation.
"""
function -(A::VectorField)
    return A * (-1)
end

"""
    *(A::VectorField, b::Number)

Scale every stored vector component and column by a number. Both nodal and
element-wise representations are supported.
"""
function *(A::VectorField, b::Number)
    if isElementwise(A)
        n = length(A.A)
        C = Vector{Matrix{Float64}}(undef, n)
        @inbounds for i in 1:n
            C[i] = A.A[i] .* b
        end
        return VectorField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, A.kind, A.sampling)
    elseif A.a != [;;]
        return VectorField([], A.a .* b, A.t, [], A.nsteps, A.type, A.model, A.kind, A.sampling)
    else
        error("*(VectorField, b): internal error")
    end
end

"""
    *(b::Number, A::VectorField)

Scale a vector field by a number; equivalent to `A*b`.
"""
function *(b::Number, A::VectorField)
    return A * b
end

"""
    /(A::VectorField, b::Number)

Divide every vector component by a number, preserving nodal or element-wise
storage. Choose a nonzero divisor for finite results.
"""
function /(A::VectorField, b::Number)
    if isElementwise(A)
        n = length(A.A)
        C = Vector{Matrix{Float64}}(undef, n)
        @inbounds for i in 1:n
            C[i] = A.A[i] ./ b
        end
        return VectorField(C, [;;], A.t, A.numElem, A.nsteps, A.type, A.model, A.kind, A.sampling)
    elseif A.a != [;;]
        return VectorField([], A.a ./ b, A.t, [], A.nsteps, A.type, A.model, A.kind, A.sampling)
    else
        error("/(VectorField, b): internal error")
    end
end

"""
    dot(A::VectorField, B::VectorField) -> ScalarField

Compute the pointwise inner product of three-component (`:v3D`) vector fields
on their intersecting element support. Nodal inputs are converted to element
values; column counts must agree. Use `expandTo3D` for two-component nodal
vector layouts before applying this operation.
"""
function dot(AA::VectorField, BB::VectorField)
    A, B = _pointwise_elements(AA, BB)

    if A.nsteps != B.nsteps
        error("*(VectorField, VectorField): nsteps od A and B are not equal ($(A.nsteps) != $(B.nsteps)")
    end
    if A.type != :v3D || B.type != :v3D
        error("*(AA::VectorField, BB::VectorField): AA and BB must be 3D vectors.")
    end

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = fld(size(AAi, 1), 3)
        nB = fld(size(BBi, 1), 3)
        nA == nB || error(
            "dot(VectorField, VectorField): incompatible local block counts on element $e: " *
            "A blocks=$nA, B blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n_nodes = nA
        used_rows = 3n_nodes

        result = Matrix{Float64}(undef, n_nodes, nsteps)

        if n_nodes > 0
            Ab = view(AAi, 1:used_rows, 1:nsteps)
            Bb = view(BBi, 1:used_rows, 1:nsteps)

            @inbounds @views for j in 1:n_nodes
                a_block = Ab[3*j-2:3*j, :]
                b_block = Bb[3*j-2:3*j, :]
                row = result[j, :]
                row .= a_block[1, :] .* b_block[1, :] .+
                        a_block[2, :] .* b_block[2, :] .+
                        a_block[3, :] .* b_block[3, :]
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return ScalarField(C, [;;], A.t, num, A.nsteps, :scalar, A.model, :field, A.sampling)
end

#=
function ⋅(AA::VectorField, BB::VectorField)
    if AA.A == []
        A = nodesToElements(AA)
    else
        A = AA
    end
    if BB.A == []
        B = nodesToElements(BB)
    else
        B = BB
    end
    if true #(A.type == :s || A.type == :e || A.type == :F) && (B.type == :s || B.type == :e || B.type == :F)
        if length(A.A) != length(B.A)
            error("*(A::VectorField, B::VectorField): size of A=$(length(A.A)) != size of B=$(length(B.A))")
        end
        if A.numElem != B.numElem
            error("*(A::VectorField, B::VectorField): vector fields are not compatible.")
        end
        nsteps = A.nsteps
        nsteps2 = B.nsteps
        if nsteps != nsteps2
            error("*(A::VectorField, B::VectorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")
        end
        C = []
        for i in 1:length(A.A)
            n = length(A.A[i]) ÷ 3
            m = length(B.A[i]) ÷ 3
            if n != m
                error("*(A::VectorField, B::VectorField): size of A.A[$i]=$(9n) != size of B.A[$j]=$(9m)")
            end
            D = zeros(n, nsteps)
            for j in 1:n
                for k in 1:nsteps
                    D[j, k] = reshape(A.A[i][3j-2:3j, k], 3, 1) ⋅ reshape(B.A[i][3j-2:3j, k], 3, 1)
                end
            end
            push!(C, D)
        end
        a = [;;]
        return ScalarField(C, a, A.t, A.numElem, A.nsteps, :scalar, A.model)
    else
        error("*(A::VectorField, B::VectorField): VectorField type ($(A.type) or $(B.type)) is not yet implemented.")
    end
end
=#

"""
    *(A::VectorField, B::VectorField) -> ScalarField

Compatibility notation for `dot(A,B)`, with the same three-component and
support requirements. Use `A ∘ B` for a dyadic product.
"""
function *(A::VectorField, B::VectorField)
    return dot(A, B)
end

"""
    ∘(A::VectorField, B::VectorField) -> TensorField

Compute the pointwise dyadic tensor `Aᵢ*Bⱼ` on the intersecting element support
of three-component vectors. Inputs are converted to element-wise storage and
must have matching column counts. Tensor entries are stored column-major.
"""
function ∘(AA::VectorField, BB::VectorField)
    A, B = _pointwise_elements(AA, BB)

    if A.nsteps != B.nsteps
        error("∘(VectorField, VectorField): nsteps od A and B are not equal ($(A.nsteps) != $(B.nsteps)")
    end
    if A.type != :v3D || B.type != :v3D
        error("∘(AA::VectorField, BB::VectorField): AA and BB must be 3D vectors.")
    end

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = fld(size(AAi, 1), 3)
        nB = fld(size(BBi, 1), 3)
        nA == nB || error(
            "∘(VectorField, VectorField): incompatible local block counts on element $e: " *
            "A blocks=$nA, B blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n_nodes = nA
        used_rows = 3n_nodes

        result = Matrix{Float64}(undef, 9n_nodes, nsteps)

        if n_nodes > 0
            Ab = view(AAi, 1:used_rows, 1:nsteps)
            Bb = view(BBi, 1:used_rows, 1:nsteps)

            @inbounds @views for j in 1:n_nodes
                dest = result[9*j-8:9*j, :]
                a_block = Ab[3*j-2:3*j, :]
                b_block = Bb[3*j-2:3*j, :]

                dest[1, :] .= a_block[1, :] .* b_block[1, :]
                dest[2, :] .= a_block[2, :] .* b_block[1, :]
                dest[3, :] .= a_block[3, :] .* b_block[1, :]

                dest[4, :] .= a_block[1, :] .* b_block[2, :]
                dest[5, :] .= a_block[2, :] .* b_block[2, :]
                dest[6, :] .= a_block[3, :] .* b_block[2, :]

                dest[7, :] .= a_block[1, :] .* b_block[3, :]
                dest[8, :] .= a_block[2, :] .* b_block[3, :]
                dest[9, :] .= a_block[3, :] .* b_block[3, :]
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return TensorField(C, [;;], A.t, num, A.nsteps, :e, A.model, :field, A.sampling)
end

#=
function ∘(AA::VectorField, BB::VectorField)
    if AA.A == []
        a = nodesToElements(AA)
    else
        a = AA
    end
    if BB.A == []
        b = nodesToElements(BB)
    else
        b = BB
    end
    G = MMatrix{3,3}([0.0 0 0; 0 0 0; 0 0 0])
    if length(a.A) != 0 && length(b.A) != 0
        if a isa VectorField && b isa VectorField
            nsteps = a.nsteps
            C = []
            for i in 1:length(a.A)
                n = length(a.A[i]) ÷ 3
                H = zeros(9n, nsteps)
                for j in 1:n
                    for k in 1:nsteps
                        e = reshape(a.A[i][3j-2:3j, k], 3, 1)
                        f = reshape(b.A[i][3j-2:3j, k], 3, 1)
                        for p in 1:3, q in 1:3
                            G[p, q] = e[p, 1] * f[q, 1]
                        end
                        H[9j-8:9j, k] = G[:]
                    end
                end
                push!(C, H)
            end
            aa = [;;]
            return TensorField(C, aa, a.t, a.numElem, a.nsteps, :e, a.model)
        else
            error("∘(a::VectorField, b::VectorField): a and b are not VectorField(s).")
        end
    else
        error("∘(a::VectorField, b::VectorField): data at nodes is not yet implemented.")
    end
end
=#

"""
    ×(a::VectorField, b::VectorField)

Element-wise 3D vector cross product on matching elements.

Returns: `VectorField`

# Examples
```julia
w = u × v
```
"""
function ×(AA::VectorField, BB::VectorField)
    A, B = _pointwise_elements(AA, BB)

    if A.nsteps != B.nsteps
        error("×(VectorField, VectorField): nsteps od A and B are not equal ($(A.nsteps) != $(B.nsteps)")
    end
    if A.type != :v3D || B.type != :v3D
        error("×(AA::VectorField, BB::VectorField): AA and BB must be 3D vectors.")
    end

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = fld(size(AAi, 1), 3)
        nB = fld(size(BBi, 1), 3)
        nA == nB || error(
            "×(VectorField, VectorField): incompatible local block counts on element $e: " *
            "A blocks=$nA, B blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        n_nodes = nA
        used_rows = 3n_nodes

        result = Matrix{Float64}(undef, used_rows, nsteps)

        if n_nodes > 0
            Ab = view(AAi, 1:used_rows, 1:nsteps)
            Bb = view(BBi, 1:used_rows, 1:nsteps)

            @inbounds @views for j in 1:n_nodes
                dest = result[3*j-2:3*j, :]
                a_block = Ab[3*j-2:3*j, :]
                b_block = Bb[3*j-2:3*j, :]
                dest[1, :] .= a_block[2, :] .* b_block[3, :] .- a_block[3, :] .* b_block[2, :]
                dest[2, :] .= a_block[3, :] .* b_block[1, :] .- a_block[1, :] .* b_block[3, :]
                dest[3, :] .= a_block[1, :] .* b_block[2, :] .- a_block[2, :] .* b_block[1, :]
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return VectorField(C, [;;], A.t, num, A.nsteps, :v3D, A.model, :field, A.sampling)
end

"""
    norm(A::VectorField)

Element-wise Euclidean norm of a `VectorField`.

Returns: `ScalarField`
"""
function norm(AA::VectorField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    nsteps = A.nsteps

    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds for i in 1:n
        Ai = A.A[i]
        rows = size(Ai, 1)
        n_nodes = fld(rows, 3)
        used_rows = 3n_nodes

        result = Matrix{Float64}(undef, n_nodes, nsteps)

        if n_nodes > 0
            Ab = view(Ai, 1:used_rows, 1:nsteps)
            @inbounds @views for j in 1:n_nodes
                block = Ab[3*j-2:3*j, :]
                result[j, :] .= sqrt.(block[1, :].^2 .+ block[2, :].^2 .+ block[3, :].^2)
            end
        end

        C[i] = result
    end

    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, :scalar, A.model, :field, A.sampling)
end

"""
    diagm(A::VectorField)

Creates a diagonal `TensorField` from a `VectorField` (dim=3), i.e., places vector
components on the tensor diagonal for each node/element.

Returns: `TensorField`
"""
function diagm(AA::VectorField)
    A = isNodal(AA) ? nodesToElements(AA) : AA
    if A isa VectorField && A.type == :v3D
        nsteps = A.nsteps
        n = length(A.A)
        C = Vector{Matrix{Float64}}(undef, n)

        @inbounds for i in 1:n
            Ai = A.A[i]
            rows = size(Ai, 1)
            n_nodes = fld(rows, 3)
            used_rows = 3n_nodes

            result = Matrix{Float64}(undef, 9n_nodes, nsteps)

            if n_nodes > 0
                Ab = view(Ai, 1:used_rows, 1:nsteps)
                @inbounds @views for j in 1:n_nodes
                    dest = result[9*j-8:9*j, :]
                    block = Ab[3*j-2:3*j, :]
                    dest .= 0.0
                    dest[1, :] .= block[1, :]
                    dest[5, :] .= block[2, :]
                    dest[9, :] .= block[3, :]
                end
            end

            C[i] = result
        end

        return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
    else
        error("diagm(A::VectorField): A is not a VectorField or dim != 3.")
    end
end

export ⋅

"""
    mapEigenValues(f, u::VectorField)

Apply the `f` function to the eigenvalues stored in a vector field.

Return a new field with transformed eigenvalues, preserving
the eigenvectors, their order, and the field metadata.
The original field remains unchanged.
"""
function mapEigenValues(f, u::VectorField)
    u.kind in (:eigen_real, :eigen_imag) ||
        error("mapEigenValues: eigenfield required.")

    v = copy(u)
    v.t .= f.(u.t)

    return v
end

###############################################################################
#                                                                             #
#                      Tensor fields operations                               #
#                                                                             #
###############################################################################

import Base.inv
import Base.transpose
import Base.adjoint
import LinearAlgebra.det
import LinearAlgebra.eigen

export det
export unitTensor
export trace

"""
    *(A::TensorField, B::TensorField)

Tensor contraction (matrix multiplication) for each element/node: reshapes 9×1 blocks
into 3×3, multiplies, then flattens back.

Returns: `TensorField`
"""
function *(AA::TensorField, BB::TensorField)
    A, B = _pointwise_elements(AA, BB)

    A.nsteps == B.nsteps || error("*(A::TensorField, B::TensorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(A.numElem, B.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = A.nsteps

    @inbounds @views for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = fld(size(AAi, 1), 9)
        nB = fld(size(BBi, 1), 9)
        nA == nB || error(
            "*(TensorField, TensorField): incompatible local block counts on element $e: " *
            "A blocks=$nA, B blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        nblocks = nA
        used_rows = 9nblocks

        result = Matrix{Float64}(undef, used_rows, nsteps)

        if nblocks > 0
            @inbounds for j in 1:nblocks
                Ab = AAi[(9*j-8):(9*j), :]
                Bb = BBi[(9*j-8):(9*j), :]
                for k in 1:nsteps
                    MA = SMatrix{3,3}(reshape(Ab[:, k], 3, 3))
                    MB = SMatrix{3,3}(reshape(Bb[:, k], 3, 3))
                    dest = view(result, 9*j-8:9*j, k)
                    dest .= (MA * MB)[:]
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return TensorField(C, [;;], A.t, num, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    ⋅(A::TensorField, B::TensorField)

Element-wise (Hadamard) product followed by summation of all components, yielding a
scalar per tensor (i.e., Frobenius inner product).

Returns: `ScalarField`
"""
function ⋅(AA::TensorField, BB::TensorField)
    A, B = _pointwise_elements(AA, BB)

    A.nsteps == B.nsteps || error("*(A::TensorField, B::TensorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(A.numElem, B.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = A.nsteps

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        nA = fld(size(AAi, 1), 9)
        nB = fld(size(BBi, 1), 9)
        nA == nB || error(
            "⋅(TensorField, TensorField): incompatible local block counts on element $e: " *
            "A blocks=$nA, B blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        nblocks = nA
        used_rows = 9nblocks

        result = Matrix{Float64}(undef, nblocks, nsteps)

        if nblocks > 0
            Ab = @view AAi[1:used_rows, 1:nsteps]
            Bb = @view BBi[1:used_rows, 1:nsteps]
            @inbounds for j in 1:nblocks
                blockA = @view Ab[(9*j-8):(9*j), :]
                blockB = @view Bb[(9*j-8):(9*j), :]
                row = view(result, j, :)
                row .= 0.0
                @inbounds for r in 1:9
                    row .+= blockA[r, :] .* blockB[r, :]
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return ScalarField(C, [;;], A.t, num, A.nsteps, :scalar, A.model, :field, A.sampling)
end

"""
    +(A::TensorField, B::TensorField) -> TensorField

Add stored 3×3 tensor entries. Nodal inputs are converted to element-wise
storage. Operands must have matching element support/order and columns.
"""
function +(AA::TensorField, BB::TensorField)
    A, B = _pointwise_elements(AA, BB)

    A.nsteps == B.nsteps || error("+(A::TensorField, B::TensorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(A.numElem, B.numElem)
    dif1 = setdiff(A.numElem, B.numElem)
    dif2 = setdiff(B.numElem, A.numElem)

    total = length(sec) + length(dif1) + length(dif2)
    C = Vector{Matrix{Float64}}(undef, total)
    num = Vector{Int}(undef, total)

    pos = 1

    @inbounds for e in sec
        ia = a_index[e]
        ib = b_index[e]
        C[pos] = A.A[ia] .+ B.A[ib]
        num[pos] = e
        pos += 1
    end

    @inbounds for e in dif1
        ia = a_index[e]
        C[pos] = A.sampling === :gll ? copy(A.A[ia]) : A.A[ia]
        num[pos] = e
        pos += 1
    end

    @inbounds for e in dif2
        ib = b_index[e]
        C[pos] = B.sampling === :gll ? copy(B.A[ib]) : B.A[ib]
        num[pos] = e
        pos += 1
    end

    return TensorField(C, [;;], A.t, num, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    -(A::TensorField, B::TensorField) -> TensorField

Subtract tensor entries with the support and storage requirements of tensor
addition. No symmetry or constitutive interpretation is imposed.
"""
function -(AA::TensorField, BB::TensorField)
    A, B = _pointwise_elements(AA, BB)

    A.nsteps == B.nsteps || error("-(A::TensorField, B::TensorField): nsteps of A=$(A.nsteps) != nsteps of B=$(B.nsteps)")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(A.numElem, B.numElem)
    dif1 = setdiff(A.numElem, B.numElem)
    dif2 = setdiff(B.numElem, A.numElem)

    total = length(sec) + length(dif1) + length(dif2)
    C = Vector{Matrix{Float64}}(undef, total)
    num = Vector{Int}(undef, total)

    pos = 1

    @inbounds for e in sec
        ia = a_index[e]
        ib = b_index[e]
        C[pos] = A.A[ia] .- B.A[ib]
        num[pos] = e
        pos += 1
    end

    @inbounds for e in dif1
        ia = a_index[e]
        C[pos] = A.sampling === :gll ? copy(A.A[ia]) : A.A[ia]
        num[pos] = e
        pos += 1
    end

    @inbounds for e in dif2
        ib = b_index[e]
        C[pos] = -B.A[ib]
        num[pos] = e
        pos += 1
    end

    return TensorField(C, [;;], A.t, num, A.nsteps, A.type, A.model, :field, A.sampling)
end

"""
    -(A::TensorField)

Return all tensor components scaled by `-1`.
"""
function -(A::TensorField)
    return A * (-1)
end

"""
    *(A::TensorField, b::VectorField) -> VectorField

Evaluate the matrix-vector product `A*b` at element nodes. The vector must
use three Cartesian components; columns must agree. Nodal data are converted
to element-wise values and the intersecting element support is used.
"""
function *(AA::TensorField, BB::VectorField)
    A, b = _pointwise_elements(AA, BB)

    b.type == :v3D || error("*(A::TensorField, b::VectorField): Multiply by 2D vector is not yet implemented.")
    A.nsteps == b.nsteps || error("*(A::TensorField, b::VectorField): nsteps of A=$(A.nsteps) != nsteps of b=$(b.nsteps)")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(b.numElem))

    sec = intersect(A.numElem, b.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = A.nsteps

    @inbounds @views for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = b.A[ib]

        rowsA = size(AAi, 1)
        rowsB = size(BBi, 1)
        nA = fld(rowsA, 9)
        nB = fld(rowsB, 3)

        nA == nB || error(
            "*(TensorField, VectorField): incompatible element block sizes: " *
            "element=$e, tensor blocks=$nA, vector blocks=$nB, " *
            "size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        nblocks = nA

        usedA = 9nblocks
        usedB = 3nblocks

        result = Matrix{Float64}(undef, usedB, nsteps)

        if nblocks > 0
            Ab = AAi[1:usedA, 1:nsteps]
            Bb = BBi[1:usedB, 1:nsteps]
            @inbounds for j in 1:nblocks
                blockA = Ab[(9*j-8):(9*j), :]
                blockB = Bb[(3*j-2):(3*j), :]
                dest = view(result, (3j-2):(3j), :)
                for k in 1:nsteps
                    MA = SMatrix{3,3}(reshape(blockA[:, k], 3, 3))
                    v = SVector{3}(blockB[:, k])
                    dest[:, k] .= MA * v
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return VectorField(C, [;;], A.t, num, A.nsteps, b.type, A.model, :field, A.sampling)
end

"""
    *(b::VectorField, A::TensorField) -> VectorField

Evaluate the row-vector/tensor product `bᵀ*A`, storing its three components
as a vector field. The same three-component, column and intersecting-support
requirements apply as for `A*b`.
"""
function *(BB::VectorField, AA::TensorField)
    A, b = _pointwise_elements(AA, BB)

    b.type == :v3D || error("*(A::TensorField, b::VectorField): Multiply by 2D vector is not yet implemented.")
    A.nsteps == b.nsteps || error("*(A::TensorField, b::VectorField): nsteps of A=$(A.nsteps) != nsteps of b=$(b.nsteps)")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(b.numElem))

    sec = intersect(A.numElem, b.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = A.nsteps

    @inbounds @views for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = b.A[ib]

        rowsA = size(AAi, 1)
        rowsB = size(BBi, 1)
        nA = fld(rowsA, 9)
        nB = fld(rowsB, 3)
        nA == nB || error(
            "*(VectorField, TensorField): incompatible local block counts on element $e: " *
            "tensor blocks=$nA, vector blocks=$nB, size(A)=$(size(AAi)), size(B)=$(size(BBi))")

        nblocks = nA
        usedA = 9nblocks
        usedB = 3nblocks

        result = Matrix{Float64}(undef, usedB, nsteps)

        if nblocks > 0
            Ab = AAi[1:usedA, 1:nsteps]
            Bb = BBi[1:usedB, 1:nsteps]
            @inbounds for j in 1:nblocks
                blockA = Ab[(9*j-8):(9*j), :]
                blockB = Bb[(3*j-2):(3*j), :]
                dest = view(result, (3*j-2):(3*j), :)
                for k in 1:nsteps
                    M = SMatrix{3,3}(reshape(blockA[:, k], 3, 3))
                    v = SVector{3}(blockB[:, k])
                    dest[:, k] .= M' * v
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return VectorField(C, [;;], A.t, num, A.nsteps, b.type, A.model, :field, A.sampling)
end

"""
    *(A::TensorField, b::Number)

Scale all tensor entries by a number, retaining their current representation
and columns.
"""
function *(AA::TensorField, b::Number)
    if isElementwise(AA)
        n = length(AA.A)
        C = Vector{Matrix{Float64}}(undef, n)
        @inbounds for i in 1:n
            C[i] = AA.A[i] .* b
        end
        return TensorField(C, [;;], AA.t, AA.numElem, AA.nsteps, AA.type, AA.model, AA.kind, AA.sampling)
    elseif AA.a != [;;]
        return TensorField(AA.A, AA.a .* b, AA.t, AA.numElem, AA.nsteps, AA.type, AA.model, AA.kind, AA.sampling)
    else
        error("*(A::TensorField, b): TensorField type ($(AA.type)) is not yet implemented.")
    end
end

"""
    *(b::Number, A::TensorField)

Scale a tensor field by a number; equivalent to `A*b`.
"""
function *(b::Number, AA::TensorField)
    return AA * b
end

"""
    /(A::TensorField, b::Number)

Divide every tensor entry by a number. Choose a nonzero divisor for finite
results; no tensor inverse is computed.
"""
function /(AA::TensorField, b::Number)
    if isElementwise(AA)
        n = length(AA.A)
        C = Vector{Matrix{Float64}}(undef, n)
        @inbounds for i in 1:n
            C[i] = AA.A[i] ./ b
        end
        return TensorField(C, [;;], AA.t, AA.numElem, AA.nsteps, AA.type, AA.model, AA.kind, AA.sampling)
    elseif AA.a != [;;]
        return TensorField(AA.A, AA.a ./ b, AA.t, AA.numElem, AA.nsteps, AA.type, AA.model, AA.kind, AA.sampling)
    else
        error("/(A::TensorField, b): TensorField type ($(AA.type)) is not yet implemented.")
    end
end

"""
    *(s::ScalarField, A::TensorField) -> TensorField

Scale each 3×3 tensor by the scalar value at the same element node and column.
Inputs are converted to element-wise data and combined on intersecting support;
column counts must agree.
"""
function *(AA::ScalarField, BB::TensorField)
    A, B = _pointwise_elements(AA, BB)

    (A.nsteps == 1 || A.nsteps == B.nsteps) || error("*(ScalarField, TensorField): nsteps of ScalarField ($(A.nsteps)) must be one or equal to TensorField ($(B.nsteps))")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps
    a_has_single_step = (A.nsteps == 1)

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        rows = size(BBi, 1)
        nblocks = fld(rows, 9)
        used_rows = 9nblocks

        result = Matrix{Float64}(undef, used_rows, nsteps)

        if nblocks > 0
            Bb = view(BBi, 1:used_rows, 1:nsteps)
            @inbounds for j in 1:nblocks
                dest = view(result, 9j-8:9j, :)
                blockB = view(Bb, 9j-8:9j, :)
                if a_has_single_step
                    dest .= blockB .* AAi[j, 1]
                else
                    dest .= blockB .* AAi[j, :]
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return TensorField(C, [;;], B.t, num, B.nsteps, B.type, B.model, :field, B.sampling)
end

"""
    *(A::TensorField, s::ScalarField) -> TensorField

Pointwise scalar scaling of tensor values, equivalent to `s*A`.
"""
function *(BB::TensorField, AA::ScalarField)
    return AA * BB
end

"""
    /(A::TensorField, s::ScalarField) -> TensorField

Divide each tensor by scalar values on the common element support, converting
nodal inputs to element-wise data. Column counts must agree; choose nonzero
scalar values for finite results.
"""
function /(BB::TensorField, AA::ScalarField)
    A, B = _pointwise_elements(AA, BB)

    (A.nsteps == 1 || A.nsteps == B.nsteps) || error("/(TensorField, ScalarField): nsteps of ScalarField ($(A.nsteps)) must be one or equal to TensorField ($(B.nsteps))")

    a_index = Dict(e => i for (i, e) in enumerate(A.numElem))
    b_index = Dict(e => i for (i, e) in enumerate(B.numElem))

    sec = intersect(B.numElem, A.numElem)
    nsec = length(sec)

    C = Vector{Matrix{Float64}}(undef, nsec)
    num = Vector{Int}(undef, nsec)

    nsteps = B.nsteps
    a_has_single_step = (A.nsteps == 1)

    @inbounds for (ii, e) in enumerate(sec)
        ia = a_index[e]
        ib = b_index[e]

        AAi = A.A[ia]
        BBi = B.A[ib]

        rows = size(BBi, 1)
        nblocks = fld(rows, 9)
        used_rows = 9nblocks

        result = Matrix{Float64}(undef, used_rows, nsteps)

        if nblocks > 0
            Bb = view(BBi, 1:used_rows, 1:nsteps)
            @inbounds for j in 1:nblocks
                dest = view(result, 9j-8:9j, :)
                blockB = view(Bb, 9j-8:9j, :)
                if a_has_single_step
                    dest .= blockB ./ AAi[j, 1]
                else
                    dest .= blockB ./ AAi[j, :]
                end
            end
        end

        C[ii] = result
        num[ii] = e
    end

    return TensorField(C, [;;], B.t, num, B.nsteps, B.type, B.model, :field, B.sampling)
end

"""
    transpose(A::TensorField)

Transposes each 3×3 tensor block.

Returns: `TensorField`
"""
function transpose(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            dest = result[9j-8:9j, :]
            for k in 1:nsteps
                M = reshape(block[:, k], 3, 3)
                dest[:, k] .= transpose(M)[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

"""
    adjoint(A::TensorField)

Adjoint (conjugate transpose) of each 3×3 tensor block.

Returns: `TensorField`
"""
function adjoint(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            dest = result[9j-8:9j, :]
            for k in 1:nsteps
                M = reshape(block[:, k], 3, 3)
                dest[:, k] .= adjoint(M)[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

"""
    unitTensor(A::TensorField)

Creates an identity tensor field (I) with the same element structure and time steps as `A`.

Returns: `TensorField`
"""
function unitTensor(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)
    ident = SMatrix{3,3}(I)

    @inbounds for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            dest = view(result, 9j-8:9j, :)
            for k in 1:nsteps
                dest[:, k] .= ident[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

"""
    trace(A::TensorField)

Computes the trace of each 3×3 tensor block.

Returns: `ScalarField`
"""
function trace(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            row = result[j, :]
            for k in 1:nsteps
                row[k] = block[1, k] + block[5, k] + block[9, k]
            end
        end

        C[i] = result
    end

    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, :scalar, A.model, :field, A.sampling)
end

"""
    det(A::TensorField)

Computes the determinant of each 3×3 tensor block.

Returns: `ScalarField`
"""
function det(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            row = result[j, :]
            for k in 1:nsteps
                M = SMatrix{3,3}(reshape(block[:, k], 3, 3))
                row[k] = det(M)
            end
        end

        C[i] = result
    end

    return ScalarField(C, [;;], A.t, A.numElem, A.nsteps, :scalar, A.model, :field, A.sampling)
end

"""
    inv(A::TensorField)

Matrix inverse of each 3×3 tensor block.

Returns: `TensorField`
"""
function inv(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            dest = result[9j-8:9j, :]
            for k in 1:nsteps
                M = SMatrix{3,3}(reshape(block[:, k], 3, 3))
                dest[:, k] .= inv(M)[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

"""
    eigen(A::TensorField) -> values::VectorField, vectors::TensorField

Compute a local 3×3 eigensystem at every element node and stored column.
Nodal input is converted to element-wise data. Eigenvalues are sorted in
descending order and eigenvectors are normalized and stored as tensor columns.
The real-valued result containers require real eigenvalues/eigenvectors;
complex local eigensystems are unsupported. Symmetry is not imposed.

This is a tensor/principal-value operation. Use [`solveEigen`](@ref) for a
global finite-element generalized eigenproblem.
"""
function eigen(AA::TensorField)
    if AA.A == []
        A = nodesToElements(AA)
    else
        A = AA
    end
    if A isa TensorField
        nsteps = A.nsteps
        C = Vector{Matrix{Float64}}(undef, length(A.A))
        c = Vector{Matrix{Float64}}(undef, length(A.A))
        @inbounds @views for (idx, Ai) in enumerate(A.A)
            nblocks = fld(size(Ai, 1), 9)
            eigenvectors = Matrix{Float64}(undef, 9nblocks, nsteps)
            eigenvalues = Matrix{Float64}(undef, 3nblocks, nsteps)
            @inbounds for j in 1:nblocks
                block = Ai[9j-8:9j, :]
                vec_dest = eigenvectors[9j-8:9j, :]
                val_dest = eigenvalues[3j-2:3j, :]
                for k in 1:nsteps
                    E = reshape(block[:, k], 3, 3)
                    vals, vecs = eigen(E, sortby=-)
                    for col in 1:3
                        v = view(vecs, :, col)
                        nrm = norm(v)
                        vecs[:, col] .= v ./ (nrm > 1e-8 ? nrm : 1.0)
                    end
                    vec_dest[:, k] .= vecs[:]
                    val_dest[:, k] .= vals
                end
            end
            C[idx] = eigenvectors
            c[idx] = eigenvalues
        end
        return VectorField(c, [;;], A.t, A.numElem, A.nsteps, :v3D, A.model, :field, A.sampling), TensorField(C, [;;], A.t, A.numElem, A.nsteps, :tensor, A.model, :field, A.sampling)
    else
        error("eigen(A::TensorField): A is not a TensorField.")
    end
end

"""
    sqrt(A::TensorField) -> TensorField

Apply Julia's matrix square root to each 3×3 tensor at element nodes, converting
nodal input first. This is a matrix function, not entry-wise square root.
Results must be representable in the real-valued field storage; matrices whose
square root is complex are unsupported.
"""
function sqrt(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            dest = result[9j-8:9j, :]
            for k in 1:nsteps
                M = reshape(block[:, k], 3, 3)
                dest[:, k] .= sqrt(M)[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

"""
    cbrt(A::TensorField) -> TensorField

Apply Julia's real matrix cube root to each local 3×3 tensor after converting
nodal input to element-wise storage. This is a matrix function, not entry-wise
cube root. The resulting local matrices must fit real-valued field storage;
Julia's matrix-function restrictions apply.
"""
function cbrt(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            dest = result[9j-8:9j, :]
            for k in 1:nsteps
                M = reshape(block[:, k], 3, 3)
                dest[:, k] .= cbrt(M)[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

"""
    log(A::TensorField) -> TensorField

Apply the matrix logarithm to each local 3×3 tensor, converting nodal data to
element-wise storage first. This is not entry-wise logarithm. A complex result
cannot be stored in the real-valued field container.
"""
function log(AA::TensorField)
    A = AA.A == [] ? nodesToElements(AA) : AA

    nsteps = A.nsteps
    n = length(A.A)
    C = Vector{Matrix{Float64}}(undef, n)

    @inbounds @views for i in 1:n
        Ai = A.A[i]
        nblocks = fld(size(Ai, 1), 9)
        result = Matrix{Float64}(undef, 9nblocks, nsteps)

        @inbounds for j in 1:nblocks
            block = Ai[9j-8:9j, :]
            dest = result[9j-8:9j, :]
            for k in 1:nsteps
                M = reshape(block[:, k], 3, 3)
                dest[:, k] .= log(M)[:]
            end
        end

        C[i] = result
    end

    return TensorField(C, [;;], A.t, A.numElem, A.nsteps, :e, A.model, :field, A.sampling)
end

###############################################################################
#                                                                             #
#                      SystemMatrix operations                                #
#                                                                             #
###############################################################################

"""
    _nodal_field_from_problem(problem::Problem, data, reference)

Construct a nodal field whose field type and model are determined by
`problem`.

The time discretization is inherited from `reference`.
"""
function _nodal_field_from_problem(
    problem::Problem,
    data::AbstractMatrix,
    reference::Union{ScalarField,VectorField,TensorField}
    )

    size(data, 1) == problem.non * problem.pdim ||
        error(
            "_nodal_field_from_problem: incompatible result size. " *
            "Expected $(problem.non * problem.pdim) rows, got $(size(data, 1))."
        )

    C = Matrix{Float64}(data)

    if problem.pdim == 1

        return ScalarField(
            Matrix{Float64}[],
            C,
            reference.t,
            Int[],
            reference.nsteps,
            :scalar,
            problem
        )

    elseif problem.pdim == 2

        return VectorField(
            Matrix{Float64}[],
            C,
            reference.t,
            Int[],
            reference.nsteps,
            :v2D,
            problem
        )

    elseif problem.pdim == 3

        return VectorField(
            Matrix{Float64}[],
            C,
            reference.t,
            Int[],
            reference.nsteps,
            :v3D,
            problem
        )

    elseif problem.pdim == 9

        return TensorField(
            Matrix{Float64}[],
            C,
            reference.t,
            Int[],
            reference.nsteps,
            :e,
            problem
        )

    else

        error(
            "_nodal_field_from_problem: unsupported field dimension " *
            "pdim=$(problem.pdim)."
        )
    end
end

"""
    *(A::SystemMatrix, B::Union{ScalarField,VectorField,TensorField})

Apply a field-level system matrix to a nodal field.

The input field must belong to `A.model`. The result belongs to
`A.test_model`, and its scalar/vector/tensor type is determined from
the test field.

If the input field is elementwise, it is converted to nodal
representation before multiplication.
"""
function *(
    A::SystemMatrix,
    BB::Union{ScalarField,VectorField,TensorField}
    )

    A.model === nothing &&
        error(
            "*(SystemMatrix, Field): block SystemMatrix multiplication " *
            "with a field is not supported."
        )

    A.test_model === nothing &&
        error(
            "*(SystemMatrix, Field): SystemMatrix has no test field."
        )

    B = elementsToNodes(BB)

    B.model === A.model ||
        error(
            "*(SystemMatrix, Field): incompatible fields. " *
            "The input field must belong to A.model."
        )

    size(A.A, 2) == size(B.a, 1) ||
        error(
            "*(SystemMatrix, Field): incompatible dimensions " *
            "$(size(A.A)) and $(size(B.a))."
        )

    C = A.A * B.a

    return _nodal_field_from_problem(
        A.test_model,
        C,
        B
    )
end

"""
    *(A::Matrix, B::Union{ScalarField,VectorField,TensorField})

Matrix–field multiplication without field-space metadata.

The result has the same field type and model as the input field.
"""
function *(
    A::Matrix,
    BB::Union{ScalarField,VectorField,TensorField}
    )

    B = elementsToNodes(BB)

    size(A, 2) == size(B.a, 1) ||
        error(
            "*(Matrix, Field): incompatible dimensions " *
            "$(size(A)) and $(size(B.a))."
        )

    C = A * B.a

    T = typeof(B)

    return T(
        Matrix{Float64}[],
        reshape(C, :, B.nsteps),
        B.t,
        Int[],
        B.nsteps,
        B.type,
        B.model
    )
end

#=
"""
    *(A::Union{SystemMatrix,Matrix}, B::Union{ScalarField,VectorField,TensorField})

Matrix–vector multiplication between a system matrix and a nodal vector field.

If the vector field is defined elementwise, it is automatically converted to
nodal representation before multiplication.

# Returns
- `VectorField` containing the nodal result with one time step.
"""
function *(A::Union{SystemMatrix,Matrix}, BB::Union{ScalarField,VectorField,TensorField})
    B = isNodal(BB) ? elementsToNodes(BB) : BB
    T = typeof(BB)

    #if B.a != [;;] && B.nsteps == 1
    type = B.type
    C = A isa Matrix ? A * B.a : A.A * B.a
    return T([], reshape(C, :, BB.nsteps), BB.t, [], BB.nsteps, type, B.model)
    #else
    #    error("*(A, B::Union{ScalarField,VectorField,TensorField}): vector field must be nodal with a single time step.")
    #end
end
=#

#=
"""
    *(A::Union{SystemMatrix,Matrix}, B::ScalarField)

Matrix–vector multiplication between a system matrix and a nodal scalar field.

If the scalar field is defined elementwise, it is automatically converted to
nodal representation before multiplication.

# Returns
- `ScalarField` containing the nodal result with one time step.
"""
function *(A::Union{SystemMatrix,Matrix}, BB::ScalarField)
    B = BB.A != [] ? elementsToNodes(BB) : BB

    if B.a != [;;] && B.nsteps == 1
        C = A isa Matrix ? A * B.a : A.A * B.a
        return ScalarField([], reshape(C, :, 1), [0.0], [], 1, :scalar, B.model)
    else
        error("*(A, B::ScalarField): scalar field must be nodal with a single time step.")
    end
end
=#


###############################################################################
# Linear solves
###############################################################################

import Base:\
"""
    \\(A::Union{SystemMatrix,Matrix}, b::Union{ScalarField,VectorField,TensorField})

Solves the linear system `A * x = b` for a nodal scalar, vectoror tensor field right-hand side.

If the field is defined elementwise, it will be converted to nodal form
before solving.

# Returns
- `ScalarField` or `VectorField` or `TensorField` containing the solution.
"""
function \(A::Union{SystemMatrix,Matrix}, BB::Union{ScalarField,VectorField,TensorField})
    B = isNodal(BB) ? elementsToNodes(BB) : BB
    T = typeof(BB)

    #if B.a != [;;] && B.nsteps == 1
        C = A isa Matrix ? A \ B.a : A.A \ B.a
        return T([], reshape(C, :, 1), BB.t, [], BB.nsteps, BB.type, BB.model)
    #else
    #    error("\\(A, b::Union{ScalarField,VectorField,TensorField}): scalar field must be nodal with a single time step.")
    #end
end

#=
"""
    \\(A::Union{SystemMatrix,Matrix}, b::VectorField)

Solves the linear system `A * x = b` for a nodal vector field right-hand side.

If the vector field is defined elementwise, it is converted to nodal form
before solving.

# Returns
- `VectorField` containing the solution.
"""

function \(A::Union{SystemMatrix,Matrix}, BB::VectorField)
    B = BB.A != [] ? elementsToNodes(BB) : BB

    if B.a != [;;] && B.nsteps == 1
        C = A isa Matrix ? A \ B.a : A.A \ B.a
        return VectorField([], reshape(C, :, 1), [0.0], [], 1, B.type, B.model)
    else
        error("\\(A, b::VectorField): vector field must be nodal with a single time step.")
    end
end
=#

###############################################################################
# Sparse RHS solves
###############################################################################

"""
    ldiv_sparse!(X::SparseMatrixCSC, K::Union{SystemMatrix,SparseMatrixCSC}, F::SparseMatrixCSC)

Solves the sparse linear system `K * X = F` column-by-column, where `F` is a
sparse matrix representing multiple right-hand sides.

# Returns
- Sparse matrix `X` containing the solution.
"""
function ldiv_sparse!(X::SparseMatrixCSC, K::Union{SystemMatrix,SparseMatrixCSC}, F::SparseMatrixCSC)
    Ffac = K isa SystemMatrix ? lu(K.A) : lu(K)
    n, m = size(F)
    x = zeros(n)
    b = zeros(n)

    I, J, V = Int[], Int[], Float64[]

    for j in 1:m
        idx, val = findnz(view(F, :, j))
        fill!(b, 0.0)
        b[idx] .= val
        ldiv!(x, Ffac, b)
        nz = findall(!iszero, x)
        append!(I, nz)
        append!(J, fill(j, length(nz)))
        append!(V, x[nz])
    end

    return sparse(I, J, V, n, m)
end


"""
    \\(K::Union{SystemMatrix,SparseMatrixCSC}, F::SparseMatrixCSC)

Solves a sparse linear system with multiple right-hand sides.

# Returns
- Sparse matrix containing the solution.
"""
function \(K::Union{SystemMatrix,SparseMatrixCSC}, F::SparseMatrixCSC)
    n = K isa SystemMatrix ? size(K.A, 1) : size(K, 1)
    X = spzeros(n, size(F, 2))
    return ldiv_sparse!(X, K, F)
end


###############################################################################
# Algebraic operations
###############################################################################

"""
    *(A::SystemMatrix, b::Number)
    *(b::Number, A::SystemMatrix)
    /(A::SystemMatrix, b::Number)

Scalar multiplication of a system matrix.
"""
function *(A::SystemMatrix, b::Number)
    SystemMatrix(A.A * b, A.model, A.test_model, A.problems, A.offsets)
end
"""
    *(b::Number, A::SystemMatrix)

Scale the sparse entries of a system matrix, preserving its field metadata.
"""
function *(b::Number, A::SystemMatrix)
    SystemMatrix(A.A * b, A.model, A.test_model, A.problems, A.offsets)
end
"""
    /(A::SystemMatrix, b::Number)

Scale sparse system entries by `inv(b)`, retaining trial/test or block metadata.
"""
function /(A::SystemMatrix, b::Number)
    SystemMatrix(A.A / b, A.model, A.test_model, A.problems, A.offsets)
end

@inline function _same_csc_pattern(
    A::SparseMatrixCSC,
    B::SparseMatrixCSC
    )
    size(A) == size(B) || return false
    length(A.nzval) == length(B.nzval) || return false
    A.colptr == B.colptr || return false
    A.rowval == B.rowval || return false
    return true
end

"""
    +(A::SystemMatrix, B::SystemMatrix)
    -(A::SystemMatrix, B::SystemMatrix)

Addition and subtraction of system matrices.

If the sparse matrices have identical CSC patterns, only the numerical
values are added or subtracted. Otherwise, the general sparse matrix
operation is used.
"""
function +(A::SystemMatrix, B::SystemMatrix)

    if _same_csc_pattern(A.A, B.A)

        C = copy(A.A)
        @. C.nzval += B.A.nzval

    else

        C = A.A + B.A

    end

    return SystemMatrix(
        C,
        A.model,
        A.test_model,
        A.problems,
        A.offsets
    )
end

"""
    -(A::SystemMatrix, B::SystemMatrix)

Subtract compatible sparse systems. Trial/test field associations and block
ordering must be consistent.
"""
function -(A::SystemMatrix, B::SystemMatrix)

    if _same_csc_pattern(A.A, B.A)

        C = copy(A.A)
        @. C.nzval -= B.A.nzval

    else

        C = A.A - B.A

    end

    return SystemMatrix(
        C,
        A.model,
        A.test_model,
        A.problems,
        A.offsets
    )
end

"""
    -(A::SystemMatrix)

Negate sparse entries while preserving field metadata.
"""
function -(A::SystemMatrix)

    C = copy(A.A)
    @. C.nzval = -C.nzval

    return SystemMatrix(
        C,
        A.model,
        A.test_model,
        A.problems,
        A.offsets
    )
end

"""
    *(A::SystemMatrix, B::SystemMatrix)

Compose two system matrices.

A `Problem` in `model` or `test_model` denotes a finite-element field
space. `nothing` denotes an anonymous algebraic space, for example the
reduced contact space.

If

    A : X -> Y
    B : Z -> X

then

    A * B : Z -> Y

The operation is not defined for assembled multifield block matrices.
"""
function *(A::SystemMatrix, B::SystemMatrix)

    # Assembled multifield systems are handled separately.
    if A.problems !== nothing || B.problems !== nothing
        error(
            "*(SystemMatrix, SystemMatrix): multiplication of assembled " *
            "multifield block systems is not supported."
        )
    end

    size(A.A, 2) == size(B.A, 1) ||
        error(
            "*(SystemMatrix, SystemMatrix): incompatible matrix dimensions " *
            "$(size(A.A)) and $(size(B.A))."
        )

    # Intermediate spaces must agree.
    #
    # `nothing === nothing` is intentional: it denotes an anonymous
    # algebraic space, such as the contact space.
    A.model === B.test_model ||
        error(
            "*(SystemMatrix, SystemMatrix): incompatible intermediate spaces. " *
            "The trial space of the left operand must equal the test space " *
            "of the right operand."
        )

    return SystemMatrix(
        A.A * B.A,
        B.model,
        A.test_model,
        nothing,
        nothing
    )
end

#=
"""
    *(A::SystemMatrix, B::SystemMatrix)

Matrix product of two field-level system matrices.

The intermediate trial/test spaces must be identical:

    A.model === B.test_model

If

    A : X -> Y
    B : Z -> X

then

    A * B : Z -> Y

and the returned matrix has

    model      = B.model
    test_model = A.test_model

This operation is intended for field-level `SystemMatrix` objects, not
already assembled multifield block systems.
"""
function *(A::SystemMatrix, B::SystemMatrix)

    A.model === nothing &&
        error(
            "*(SystemMatrix, SystemMatrix): left operand must be a field-level SystemMatrix."
        )

    B.model === nothing &&
        error(
            "*(SystemMatrix, SystemMatrix): right operand must be a field-level SystemMatrix."
        )

    A.test_model === nothing &&
        error(
            "*(SystemMatrix, SystemMatrix): left operand has no test model."
        )

    B.test_model === nothing &&
        error(
            "*(SystemMatrix, SystemMatrix): right operand has no test model."
        )

    A.model === B.test_model ||
        error(
            "*(SystemMatrix, SystemMatrix): incompatible intermediate fields."
        )

    size(A.A, 2) == size(B.A, 1) ||
        error(
            "*(SystemMatrix, SystemMatrix): incompatible matrix dimensions " *
            "$(size(A.A)) and $(size(B.A))."
        )

    C = A.A * B.A

    return SystemMatrix(
        C,
        B.model,
        A.test_model
    )
end
=#

#=
"""
    +(A::SystemMatrix, B::SystemMatrix)
    -(A::SystemMatrix, B::SystemMatrix)

Addition and subtraction of system matrices.
"""
function +(A::SystemMatrix, B::SystemMatrix)
    SystemMatrix(A.A + B.A, A.model, A.test_model, A.problems, A.offsets)
end
function -(A::SystemMatrix, B::SystemMatrix)
    SystemMatrix(A.A - B.A, A.model, A.test_model, A.problems, A.offsets)
end
function -(A::SystemMatrix)
    SystemMatrix(-A.A, A.model, A.test_model, A.problems, A.offsets)
end
=#

###############################################################################
# Optional but recommended utilities
###############################################################################

import Base:copy
"""
    copy(K::SystemMatrix)

Returns a deep copy of the system matrix.
"""
copy(K::SystemMatrix) = SystemMatrix(copy(K.A), K.model, K.test_model, K.problems, K.offsets)


import Base:transpose,adjoint
import SparseArrays: sparse
"""
    transpose(K::SystemMatrix)
    adjoint(K::SystemMatrix)

Transpose / adjoint of a system matrix.
"""
transpose(K::SystemMatrix) = SystemMatrix(sparse(transpose(K.A)), K.test_model, K.model, K.problems, K.offsets)
"""
    adjoint(K::SystemMatrix)

Return a sparse adjoint matrix with trial/test metadata exchanged. The numeric
array is materialized rather than retained as a lazy adjoint wrapper.
"""
adjoint(K::SystemMatrix)   = SystemMatrix(sparse(adjoint(K.A)), K.test_model, K.model, K.problems, K.offsets)


import LinearAlgebra: issymmetric
"""
    issymmetric(K::SystemMatrix)

Checks whether the system matrix is symmetric.
"""
issymmetric(K::SystemMatrix) = issymmetric(K.A)

import Base:getindex,setindex!,size,axes,eltype

"""
    getindex(K::SystemMatrix, I...)

Indexing operation for `SystemMatrix`.

Forwards all indexing operations to the underlying sparse matrix `K.A`,
allowing a `SystemMatrix` to be indexed in the same way as a
`SparseMatrixCSC`.

Examples include:
- `K[i, j]`
- `K[:, j]`, `K[i, :]`
- `K[a:b, c:d]`
- `K[v1, v2]` where `v1` and `v2` are index vectors.
"""
@inline getindex(K::SystemMatrix, I...) = getindex(K.A, I...)


"""
    setindex!(K::SystemMatrix, v, I...)

In-place assignment for `SystemMatrix`.

Forwards indexed assignment to the underlying sparse matrix `K.A`,
enabling modifications such as:
- `K[i, j] = v`
- `K[a:b, c:d] .= v`
- `K[v1, v2] .= submatrix`

Note that assignment follows the semantics and performance characteristics
of `SparseMatrixCSC`.
"""
@inline setindex!(K::SystemMatrix, v, I...) = setindex!(K.A, v, I...)


"""
    size(K::SystemMatrix)

Return the size of the system matrix.

Equivalent to `size(K.A)`.
"""
size(K::SystemMatrix) = size(K.A)
"""
    size(K::SystemMatrix, n::Int64)

Return dimension `n` of the underlying sparse array.
"""
size(K::SystemMatrix, n::Int64) = size(K.A, n)

import LinearAlgebra: norm

"""
    norm(A::SystemMatrix)

Return the norm of a SystemMatrix.

Equivalent to norm(A.A).
"""
norm(A::SystemMatrix) = norm(A.A)

"""
    axes(K::SystemMatrix)

Return the valid index ranges for the system matrix.

Equivalent to `axes(K.A)`.
"""
axes(K::SystemMatrix) = axes(K.A)


"""
    eltype(K::SystemMatrix)

Return the element type of the system matrix.

Equivalent to `eltype(K.A)`.
"""
eltype(K::SystemMatrix) = eltype(K.A)

struct LeftAppliedMatrix{F,M}
    u::F
    K::M
end

#import Base.*

"""
    *(u::Union{ScalarField,VectorField,TensorField}, K::SystemMatrix)

Start a field/matrix bilinear contraction. Complete it with a compatible field
`v` as `u*K*v` (or the real-field adjoint notation) to evaluate `uᵀ*K*v` for
each stored column. The intermediate object is not a solution field.
"""
*(u::Union{ScalarField,VectorField,TensorField}, K::SystemMatrix) = LeftAppliedMatrix(u, K)

"""
    *(left_applied_matrix, v::Union{ScalarField,VectorField,TensorField})

Complete a bilinear field/matrix contraction such as `u*K*v`. Both fields are
converted to nodal storage. Return one number for a single column, otherwise a
vector with one scalar contraction per column. Dimensions and column counts
must match the matrix.
"""
function *(tmp::LeftAppliedMatrix, v0::Union{ScalarField,VectorField,TensorField})
    u = elementsToNodes(tmp.u)
    v = elementsToNodes(v0)
    K = tmp.K
    n = size(u.a, 1)
    m = size(v.a, 1)
    N = size(K.A, 1)
    M = size(K.A, 2)
    ts1 = size(u.a, 2)
    ts2 = size(v.a, 2)
    if n != N || M != m || ts1 != ts2
        error("u' * K * v: size mismatch - ($(ts1)×$(n)) * ($(N)×$(M)) * ($(m)×$(ts2))")
    end
    if ts1 == 1
        return dot(u.a, K.A * v.a)
    else
        res = Vector{Float64}(undef, ts1)
        for i in 1:ts1
            ui = view(u.a, :, i)
            vi = view(v.a, :, i)
            res[i] = dot(ui, K.A * vi)
        end
        return res
    end
end

###############################################################################
#                                                                             #
#                      Transformation operations                              #
#                                                                             #
###############################################################################

"""
    *(A::Transformation, B::Transformation) -> Transformation

Compose nodal transformation matrices. Node counts and component dimensions
must match; return a new sparse transformation.
"""
function *(A::Transformation, B::Transformation)
    if A.non != B.non || A.dim != B.dim
        error("*(A::Transformation, B::Transformation): size missmatch non = $(A.non) ≠ $(B.non), dim = $(A.dim) ≠ $(B.dim).")
    end
    return Transformation(dropzeros(A.T * B.T), A.non, A.dim)
end

"""
    *(A::Transformation, v::VectorField) -> VectorField

Apply the global nodal transformation to all vector columns. Element-wise
input is first projected to nodes. Transformation and vector DOF counts must
match; return nodal values.
"""
function *(A::Transformation, BB::VectorField)
    if BB.A != []
        B = elementsToNodes(BB)
    else
        B = BB
    end
    n = size(B.a, 1)
    non = A.non
    dim = A.dim
    if dim * non == n
        if B.A == []
            v = A.T * B.a
            return VectorField([], v, B.t, [], length(B.t), B.type, B.model)
        else
            error("*(A::Transformation, B::VectorField): B contains element data instead of nodal data.")
        end
    else
        error("*(A::Transformation, B::VectorField): size missmatch A.dim * A.non = $dim * $non ≠ $n = size(B.a, 1).")
    end
end

"""
    *(v::VectorField, A::Transformation) -> VectorField

Right-apply a nodal transformation to the vector's row representation,
equivalent to transforming nodal columns by `A.T'`. Element input is converted
to nodal storage; DOF dimensions must agree.
"""
function *(BB::VectorField, A::Transformation)
    if BB.A != []
        B = elementsToNodes(BB)
    else
        B = BB
    end
    n = size(B.a, 1)
    non = A.non
    dim = A.dim
    if dim * non == n
        if B.A == []
            v = (B.a' * A.T)'
            return VectorField([], v, B.t, [], length(B.t), B.type, B.model)
        else
            error("*(B::VectorField, A::Transformation): B contains element data instead of nodal data.")
        end
    else
        error("*(B::VectorField, A::Transformation): size missmatch A.dim * A.non = $dim * $non ≠ $n = size(B.a, 1).")
    end
end

"""
    *(A::Transformation, T::TensorField) -> TensorField

Apply the transformation to each tensor column-space direction using the
implemented nodal tensor transformation. Element-wise input is projected to
nodes; compatible three-component geometry and tensor storage are required.
For result basis changes use [`rotateResult`](@ref).
"""
function *(A::Transformation, BB::TensorField)
    if BB.A != []
        B = elementsToNodes(BB)
    else
        B = BB
    end
    n = size(B.a, 1)
    m = size(B.a, 2)
    non = A.non
    dim = A.dim
    if B.A == []
        C = zeros(3non, 3)
        D = zeros(3non, 3)
        E = zeros(n, m)
        T = []
        I = []
        J = []
        V = Float64[]
        #T1 = zeros(9)
        I0 = [1, 2, 3, 1, 2, 3, 1, 2, 3]
        J0 = [1, 1, 1, 2, 2, 2, 3, 3, 3]
        if dim == 2
            for i in 1:non
                T1 = [A.T[2i-1, 2i-1], A.T[2i, 2i-1], 0, A.T[2i-1, 2i], A.T[2i, 2i], 0, 0, 0, 1]
                Idx = I0 .+ (3i - 3)
                Jdx = J0 .+ (3i - 3)
                append!(I, Idx)
                append!(J, Jdx)
                append!(V, T1)
            end
            fn(x, y) = y
            T = sparse(I, J, V, 3non, 3non, fn)
            dropzeros!(T)
        elseif dim == 3
            T = A.T
        else
            error("*(A::Transformation, B::TensorField): dim of A is $dim")
        end
        for k in 1:m
            for i in 1:non
                for j = 1:3
                    C[3i-2:3i, j] = B.a[9i-9+3j-2:9i-9+3j, k]
                end
            end
            D = T * C
            for i in 1:non
                for j = 1:3
                    E[9i-9+3j-2:9i-9+3j, k] = D[3i-2:3i, j]
                end
            end
        end
        return TensorField([], E, B.t, [], length(B.t), B.type, B.model)
    else
        error("*(A::Transformation, B::TensorField): B contains element data instead of nodal data.")
    end
end

"""
    *(T::TensorField, A::Transformation) -> TensorField

Right-apply the nodal transformation to tensor values after conversion to
nodal storage. See [`rotateResult`](@ref) for complete local-basis result
conversion and its supported layouts.
"""
function *(BB::TensorField, A::Transformation)
    if BB.A != []
        B = elementsToNodes(BB)
    else
        B = BB
    end
    n = size(B.a, 1)
    m = size(B.a, 2)
    non = A.non
    dim = A.dim
    if B.A == []
        C = zeros(3, 3non)
        D = zeros(3, 3non)
        E = zeros(n, m)
        T = []
        I = []
        J = []
        V = Float64[]
        #T1 = zeros(9)
        I0 = [1, 2, 3, 1, 2, 3, 1, 2, 3]
        J0 = [1, 1, 1, 2, 2, 2, 3, 3, 3]
        if dim == 2
            for i in 1:non
                T1 = [A.T[2i-1, 2i-1], A.T[2i, 2i-1], 0, A.T[2i-1, 2i], A.T[2i, 2i], 0, 0, 0, 1]
                Idx = I0 .+ (3i - 3)
                Jdx = J0 .+ (3i - 3)
                append!(I, Idx)
                append!(J, Jdx)
                append!(V, T1)
            end
            fn(x, y) = y
            T = sparse(I, J, V, 3non, 3non, fn)
            dropzeros!(T)
        elseif dim == 3
            T = A.T
        else
            error("*(A::Transformation, B::TensorField): dim of A is $dim")
        end
        for k in 1:m
            for i in 1:non
                for j = 1:3
                    C[1:3, 3i-3+j] = B.a[9i-9+3j-2:9i-9+3j, k]
                end
            end
            D = C * T
            for i in 1:non
                for j = 1:3
                    E[9i-9+3j-2:9i-9+3j, k] = D[1:3, 3i-3+j]
                end
            end
        end
        return TensorField([], E, B.t, [], length(B.t), B.type, B.model)
    else
        error("*(B::TensorField, A::Transformation): B contains element data instead of nodal data.")
    end
end

"""
    transpose(A::Transformation) -> Transformation

Transpose the sparse transformation, preserving node count and dimension.
"""
function transpose(A::Transformation)
    return Transformation(sparse(transpose(A.T)), A.non, A.dim)
end

"""
    adjoint(A::Transformation) -> Transformation

Return the adjoint nodal transformation (equivalent to transpose for these
real-valued matrices).
"""
function adjoint(A::Transformation)
    return Transformation(sparse(adjoint(A.T)), A.non, A.dim)
end

"""
    *(A::Transformation, K::SystemMatrix) -> SystemMatrix

Left-multiply sparse system entries by `A.T`, retaining the system's field
associations. The caller is responsible for compatible dimensions and basis
interpretation.
"""
function *(A::Transformation, B::SystemMatrix)
    n = size(B.A, 1)
    non = A.non
    dim = A.dim
    if dim * non == n
        return SystemMatrix(dropzeros(A.T * B.A), B.model, B.test_model, B.problems, B.offsets)
    else
        error("*(A::Transformation, B::SystemMatrix): size missmatch dim * non = $dim * $non ≠ $n.")
    end
end

"""
    *(K::SystemMatrix, A::Transformation) -> SystemMatrix

Right-multiply sparse system entries by `A.T`, retaining the system's field
associations. This numerical transformation does not rebind field descriptors.
"""
function *(B::SystemMatrix, A::Transformation)
    n = size(B.A, 1)
    non = A.non
    dim = A.dim
    if dim * non == n
        return SystemMatrix(dropzeros(B.A * A.T), B.model, B.test_model, B.problems, B.offsets)
    else
        error("*(A::Transformation, B::SystemMatrix): size missmatch dim * non = $dim * $non ≠ $n.")
    end
end


"""
    *(T::Transformation, f::SystemVector) -> SystemVector

Apply a square transformation to a system vector.

All right-hand-side columns are transformed, while the field
metadata and degree-of-freedom ordering are preserved.

Use `T' * f` to transform generalized forces consistently
with the stiffness transformation `T' * K * T`.
"""
function *(T::Transformation, f::SystemVector)

    n = size(f.a, 1)

    size(T.T) == (n, n) ||
        throw(DimensionMismatch(
            "Transformation and SystemVector dimensions do not match."
        ))

    return SystemVector(
        T.T * f.a,
        f.model,
        f.problems,
        f.offsets
    )
end

###############################################################################
#                                                                             #
#                  Differential operators operations                          #
#                                                                             #
###############################################################################

"""
    ∘(A::Union{ScalarField,VectorField}, D::Function)

Right application of differential operator `D` to field `A`.
- If `D == ∇` and `A` is `ScalarField`: returns `grad(A)`.
- If `D == ∇` and `A` is `VectorField`: returns `grad(A)`.

Returns: `VectorField` or `TensorField`

# Examples
```julia
# 3D (assumes `problem` and a "body" physical group are defined)
S = scalarField(problem, [field("body", f=(x,y,z)->x*y)])
G = S ∘ ∇      # grad of scalar field
V = vectorField(problem, [field("body", fx=x->x, fy=y->y, fz=z->z)])
H = V ∘ ∇      # grad of vector field (tensor)
```
"""
function ∘(A::Union{ScalarField,VectorField}, D::Function)
    if D == ∇
        return grad(A)
    else
        error("⋅(A::Union{ScalarField,VectorField}, D::Function): D is not a differential operator.")
    end
end

"""
    ∘(D::Function, A::Union{ScalarField,VectorField})

Left application of differential operator `D` to field `A`.
- If `D == ∇` and `A` is `ScalarField`: returns `grad(A)`.
- If `D == ∇` and `A` is `VectorField`: returns `grad(A)'` (transpose).

Returns: `VectorField` or `TensorField`

# Examples
```julia
# 3D (assumes `problem` and a "body" physical group are defined)
V = vectorField(problem, [field("body", fx=x->x, fy=y->y, fz=z->z)])
T = ∇ ∘ V      # equals grad(V)'
```
"""
function ∘(D::Function, A::Union{ScalarField,VectorField})
    if D == ∇
        if A isa ScalarField
            return grad(A)
        elseif A isa VectorField
            return grad(A)'
        end
    else
        error("⋅(A::Union{ScalarField,VectorField}, D::Function): D is not a differential operator.")
    end
end

"""
    ⋅(A::Union{VectorField,TensorField}, D::Function)

Right contraction with the differential operator. With `D == ∇`:
- If `A` is `VectorField`: returns `div(A)` (scalar field).
- If `A` is `TensorField`: returns `div(A)` (vector field).

Returns: `ScalarField` or `VectorField`

# Examples
```julia
# 3D (assumes `problem` and a "body" physical group are defined)
V = vectorField(problem, [field("body", fx=x->x, fy=y->y, fz=z->z)])
divV = V ⋅ ∇   # ScalarField
```
"""
function ⋅(A::Union{VectorField,TensorField}, D::Function)
    if D == ∇
        return div(A)
    else
        error("⋅(A::Union{VectorField,TensorField}, D::Function): D is not a differential operator.")
    end
end

"""
    ⋅(D::Function, A::Union{VectorField,TensorField})

Left contraction with the differential operator. With `D == ∇`:
- If `A` is `VectorField`: returns `div(A)`.
- If `A` is `TensorField`: returns `div(A')`.

Returns: `ScalarField` or `VectorField`

# Examples
```julia
# 3D (assumes `problem` and a "body" physical group are defined)
T = tensorField(problem, [field("body", fz=z->z)])
DV = ∇ ⋅ T     # VectorField (divergence of tensor)
```
"""
function ⋅(D::Function, A::Union{VectorField,TensorField})
    if D == ∇
        if A isa VectorField
            return div(A)
        elseif A isa TensorField
            return div(A')
        end
    else
        error("⋅(D::Function, A::Union{VectorField,TensorField}): D is not a differential operator.")
    end
end

"""
    ×(D::Function, A::VectorField)

Left curl. With `D == ∇`, returns `curl(A)`.

Returns: `VectorField`

# Examples
```julia
# 3D (assumes `problem` and a "body" physical group are defined)
V = vectorField(problem, [field("body", fx=x->0, fy=x->x, fz=z->0)])
C = ∇ × V
```
"""
function ×(D::Function, A::VectorField)
    if D == ∇
        return curl(A)
    else
        error("×(D::Function, A::VectorField): D is not a differential operator.")
    end
end

"""
    ×(A::VectorField, D::Function)

Right curl with sign convention. With `D == ∇`, returns `-curl(A)`.

Returns: `VectorField`

# Examples
```julia
# 3D (assumes `problem` and a "body" physical group are defined)
V = vectorField(problem, [field("body", fx=x->0, fy=x->x, fz=z->0)])
Cneg = V × ∇   # -curl(V)
```
"""
function ×(A::VectorField, D::Function)
    if D == ∇
        return curl(A) * (-1)
    else
        error("×(A::VectorField, D::Function): D is not a differential operator.")
    end
end
