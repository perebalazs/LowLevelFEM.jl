###############################################################################
#                                                                             #
#                              spectral.jl                                    #
#                                                                             #
#  Experimental spectral-element basis transformations.                      #
#                                                                             #
#  Current scope:                                                            #
#      - 1D Line elements                                                     #
#      - 2D Quadrangle and 3D Hexahedron tensor-product elements               #
#      - Legendre-Gauss-Lobatto nodal basis                                   #
#      - homogeneous polynomial order                                         #
#      - GLL quadrature through the shared weak-form assemblers              #
#                                                                             #
#  The ordinary LowLevelFEM/Gmsh Lagrange space remains the global storage    #
#  space. Only the solver-side spectral space is compact.                     #
#                                                                             #
###############################################################################

using LinearAlgebra
using SparseArrays

export spectralTransformation


# =============================================================================
# Legendre-Gauss-Lobatto helpers
# =============================================================================

"""
    _sem_legendre_pair(p, x)

Return `(Pp, Ppm1)`, where `Pp = P_p(x)` and `Ppm1 = P_{p-1}(x)`.
"""
function _sem_legendre_pair(
    p::Integer,
    x::Real
)
    p >= 0 ||
        throw(
            ArgumentError(
                "Polynomial order must be non-negative."
            )
        )

    p == 0 &&
        return (1.0, 0.0)

    P0 = 1.0
    P1 = Float64(x)

    p == 1 &&
        return (P1, P0)

    for k in 2:Int(p)
        Pk =
            ((2k - 1) * x * P1 - (k - 1) * P0) / k

        P0, P1 =
            P1, Pk
    end

    return P1, P0
end


"""
    _sem_gll(p; tol=1e-14, maxiter=100)

Compute the `p+1` Legendre-Gauss-Lobatto nodes and quadrature weights on
`[-1, 1]`.
"""
function _sem_gll(
    p::Integer;
    tol::Real=1e-14,
    maxiter::Integer=100
)
    p >= 1 ||
        throw(
            ArgumentError(
                "Polynomial order must be at least one."
            )
        )

    p0 = Int(p)

    ξ =
        zeros(Float64, p0 + 1)

    ξ[1] = -1.0
    ξ[end] = 1.0

    for k in 1:p0-1
        x =
            -cos(pi * k / p0)

        converged = false

        for _ in 1:Int(maxiter)
            Pp, Ppm1 =
                _sem_legendre_pair(
                    p0,
                    x
                )

            dPp =
                p0 *
                (Ppm1 - x * Pp) /
                (1 - x^2)

            ddPp =
                (
                    2x * dPp -
                    p0 * (p0 + 1) * Pp
                ) /
                (1 - x^2)

            Δx =
                dPp / ddPp

            x -= Δx

            if abs(Δx) <=
               tol * max(1.0, abs(x))
                converged = true
                break
            end
        end

        converged ||
            error(
                "_sem_gll: Newton iteration did not converge " *
                "for polynomial order $p0."
            )

        ξ[k + 1] = x
    end

    sort!(ξ)

    w =
        similar(ξ)

    for i in eachindex(ξ)
        Pp, _ =
            _sem_legendre_pair(
                p0,
                ξ[i]
            )

        w[i] =
            2 /
            (
                p0 *
                (p0 + 1) *
                Pp^2
            )
    end

    return ξ, w
end


"""
    _sem_barycentric_weights(nodes)

Compute barycentric interpolation weights for distinct interpolation nodes.
"""
function _sem_barycentric_weights(
    nodes::AbstractVector
)
    n =
        length(nodes)

    w =
        ones(Float64, n)

    for j in 1:n
        for k in 1:n
            j == k &&
                continue

            w[j] /=
                nodes[j] - nodes[k]
        end
    end

    return w
end


"""
    _sem_lagrange_matrix(nodes, points; atol=1e-13)

Return the Lagrange interpolation matrix that maps nodal values at `nodes`
to values at `points`.
"""
function _sem_lagrange_matrix(
    nodes::AbstractVector,
    points::AbstractVector;
    atol::Real=1e-13
)
    xnodes =
        Float64.(nodes)

    xpoints =
        Float64.(points)

    n =
        length(xnodes)

    m =
        length(xpoints)

    bw =
        _sem_barycentric_weights(
            xnodes
        )

    N =
        zeros(Float64, m, n)

    for q in 1:m
        x =
            xpoints[q]

        hit =
            findfirst(
                j ->
                    isapprox(
                        x,
                        xnodes[j];
                        atol=atol,
                        rtol=0.0
                    ),
                1:n
            )

        if hit !== nothing
            N[q, hit] = 1.0
        else
            a =
                bw ./ (x .- xnodes)

            N[q, :] .=
                a ./ sum(a)
        end
    end

    return N
end


# =============================================================================
# Direct CSC transformation assembly helpers
# =============================================================================

const _SEM_ENTRY_TOL = 100eps(Float64)

@inline _sem_keep_entry(v::Real) = abs(v) > _SEM_ENTRY_TOL

"""
    _sem_finalize_column_pattern!(columns)

Sort and deduplicate row indices collected for each CSC column.
"""
function _sem_finalize_column_pattern!(
    columns::Vector{Vector{Int}}
)
    for rows in columns
        sort!(rows)
        unique!(rows)
    end

    return columns
end

"""
    _sem_csc_from_column_pattern(m, n, columns)

Allocate an empty `SparseMatrixCSC{Float64,Int}` with an already known
column-wise sparsity pattern. No I/J/V triplet representation is created.
"""
function _sem_csc_from_column_pattern(
    m::Integer,
    n::Integer,
    columns::Vector{Vector{Int}}
)
    length(columns) == n ||
        error("Internal spectral CSC error: invalid number of columns.")

    _sem_finalize_column_pattern!(columns)

    colptr = Vector{Int}(undef, Int(n) + 1)
    colptr[1] = 1

    total_nnz = 0
    @inbounds for j in 1:Int(n)
        total_nnz += length(columns[j])
        colptr[j + 1] = total_nnz + 1
    end

    rowval = Vector{Int}(undef, total_nnz)
    nzval = zeros(Float64, total_nnz)

    pos = 1
    @inbounds for j in 1:Int(n)
        rows = columns[j]
        if !isempty(rows)
            copyto!(rowval, pos, rows, 1, length(rows))
            pos += length(rows)
        end
    end

    return SparseMatrixCSC(
        Int(m),
        Int(n),
        colptr,
        rowval,
        nzval
    )
end

@inline function _sem_csc_position(
    rowval::Vector{Int},
    lo::Int,
    hi::Int,
    row::Int
)
    while lo <= hi
        mid = (lo + hi) >>> 1
        r = rowval[mid]

        if r < row
            lo = mid + 1
        elseif r > row
            hi = mid - 1
        else
            return mid
        end
    end

    return 0
end

"""
    _sem_set_unique!(A, row, col, value; atol=1e-12)

Write a value into a preallocated CSC pattern. If a neighbouring element has
already generated the same global entry, verify that both values agree rather
than summing them.
"""
function _sem_set_unique!(
    A::SparseMatrixCSC{Float64,Int},
    row::Integer,
    col::Integer,
    value::Real;
    atol::Real=1e-12
)
    v = Float64(value)
    _sem_keep_entry(v) || return nothing

    j = Int(col)
    i = Int(row)
    lo = A.colptr[j]
    hi = A.colptr[j + 1] - 1
    pos = _sem_csc_position(A.rowval, lo, hi, i)

    pos != 0 ||
        error(
            "Internal spectral CSC error: entry ($i, $j) is missing " *
            "from the precomputed pattern."
        )

    old = A.nzval[pos]

    if iszero(old)
        A.nzval[pos] = v
    else
        isapprox(old, v; atol=atol, rtol=atol) ||
            error(
                "spectralTransformation: inconsistent transformation " *
                "entry ($i, $j): $old vs. $v."
            )
    end

    return nothing
end

"""
    _sem_nodal_prolongation(P, data, numbered)

Build the scalar nodal FEM-from-GLL prolongation directly in CSC format.
"""
function _sem_nodal_prolongation(
    P::Problem,
    data,
    numbered
)
    elements = data.elements
    type_cache = data.type_cache
    spectral_conn = numbered.connectivity
    nSpectral = numbered.count

    columns = [Int[] for _ in 1:nSpectral]

    for ie in eachindex(elements)
        elem = elements[ie]
        cache = type_cache[elem.et]
        sconn = spectral_conn[ie]

        @inbounds for b in 1:cache.nSem
            col = sconn[b]
            rows = columns[col]

            for a in 1:cache.nFem
                v = cache.Te[a, b]
                _sem_keep_entry(v) || continue

                push!(
                    rows,
                    _sem_global_node(P, elem.nodes[a])
                )
            end
        end
    end

    T = _sem_csc_from_column_pattern(
        P.non,
        nSpectral,
        columns
    )

    for ie in eachindex(elements)
        elem = elements[ie]
        cache = type_cache[elem.et]
        sconn = spectral_conn[ie]

        @inbounds for b in 1:cache.nSem
            col = sconn[b]

            for a in 1:cache.nFem
                v = cache.Te[a, b]
                _sem_keep_entry(v) || continue

                row = _sem_global_node(P, elem.nodes[a])
                _sem_set_unique!(T, row, col, v)
            end
        end
    end

    return T
end

"""
    _sem_spectral_owners(data, numbered)

For each shared spectral node, store the first element/local-node pair that
represents it. This reproduces the restriction convention used by the original
implementation without a global entry dictionary.
"""
function _sem_spectral_owners(
    data,
    numbered
)
    nSpectral = numbered.count
    owner_element = zeros(Int, nSpectral)
    owner_local = zeros(Int, nSpectral)

    for ie in eachindex(data.elements)
        cache = data.type_cache[data.elements[ie].et]
        sconn = numbered.connectivity[ie]

        @inbounds for a in 1:cache.nSem
            s = sconn[a]

            if owner_element[s] == 0
                owner_element[s] = ie
                owner_local[s] = a
            end
        end
    end

    all(x -> !iszero(x), owner_element) ||
        error("Internal spectral error: unowned spectral node detected.")

    return owner_element, owner_local
end

"""
    _sem_nodal_restriction(P, data, numbered)

Build the scalar nodal GLL-from-FEM restriction directly in CSC format.
"""
function _sem_nodal_restriction(
    P::Problem,
    data,
    numbered
)
    nSpectral = numbered.count
    owner_element, owner_local =
        _sem_spectral_owners(data, numbered)

    # R has full FEM nodes as columns and compact spectral nodes as rows.
    columns = [Int[] for _ in 1:P.non]

    @inbounds for spectral_node in 1:nSpectral
        ie = owner_element[spectral_node]
        a = owner_local[spectral_node]
        elem = data.elements[ie]
        cache = data.type_cache[elem.et]

        for b in 1:cache.nFem
            v = cache.Re[a, b]
            _sem_keep_entry(v) || continue

            col = _sem_global_node(P, elem.nodes[b])
            push!(columns[col], spectral_node)
        end
    end

    R = _sem_csc_from_column_pattern(
        nSpectral,
        P.non,
        columns
    )

    @inbounds for spectral_node in 1:nSpectral
        ie = owner_element[spectral_node]
        a = owner_local[spectral_node]
        elem = data.elements[ie]
        cache = data.type_cache[elem.et]

        for b in 1:cache.nFem
            v = cache.Re[a, b]
            _sem_keep_entry(v) || continue

            col = _sem_global_node(P, elem.nodes[b])
            _sem_set_unique!(R, spectral_node, col, v)
        end
    end

    return R
end

"""
    _sem_expand_components(A, pdim)

Expand a scalar nodal transformation to node-major field DOF ordering without
forming a Kronecker product or an intermediate triplet representation.
"""
function _sem_expand_components(
    A::SparseMatrixCSC{Float64,Int},
    pdim::Integer
)
    d = Int(pdim)
    d >= 1 || error("Internal spectral error: pdim must be positive.")
    d == 1 && return A

    m, n = size(A)
    nnzA = nnz(A)

    colptr = Vector{Int}(undef, n * d + 1)
    rowval = Vector{Int}(undef, nnzA * d)
    nzval = Vector{Float64}(undef, nnzA * d)

    pos = 1
    colptr[1] = 1

    @inbounds for j in 1:n
        p1 = A.colptr[j]
        p2 = A.colptr[j + 1] - 1

        for comp in 1:d
            jfull = (j - 1) * d + comp

            for p in p1:p2
                rowval[pos] = (A.rowval[p] - 1) * d + comp
                nzval[pos] = A.nzval[p]
                pos += 1
            end

            colptr[jfull + 1] = pos
        end
    end

    pos == nnzA * d + 1 ||
        error("Internal spectral CSC error while expanding field components.")

    return SparseMatrixCSC(
        m * d,
        n * d,
        colptr,
        rowval,
        nzval
    )
end

"""
    _sem_transformation_matrices(P, data, numbered)

Build the full field prolongation and restriction matrices directly in CSC
format. The scalar nodal pattern is assembled once and then expanded over field
components.
"""
function _sem_transformation_matrices(
    P::Problem,
    data,
    numbered
)
    Tnode = _sem_nodal_prolongation(P, data, numbered)
    Rnode = _sem_nodal_restriction(P, data, numbered)

    T = _sem_expand_components(Tnode, P.pdim)
    R = _sem_expand_components(Rnode, P.pdim)

    return T, R
end


# =============================================================================
# Current LowLevelFEM global numbering adapter
# =============================================================================

"""
    _sem_check_global_numbering(P, nodeTags)

Verify the global Gmsh numbering convention currently used by LowLevelFEM.

At present LowLevelFEM uses Gmsh node tags directly in the global algebraic
numbering. Therefore the full model must use contiguous node tags `1:P.non`.
If Gmsh leaves gaps in the numbering, call `renumberNodes!` before creating
the `Problem`.

This check is intentionally isolated so that a future compact global node
numbering can be introduced without changing the spectral-element logic.
"""
function _sem_check_global_numbering(
    P::Problem,
    nodeTags
)
    tags =
        sort!(
            Int.(collect(nodeTags))
        )

    expected =
        collect(1:P.non)

    tags == expected ||
        error(
            "spectralTransformation: the current LowLevelFEM global " *
            "numbering requires contiguous Gmsh node tags 1:P.non. " *
            "Call renumberNodes! before creating the Problem."
        )

    return nothing
end


"""
    _sem_global_node(P, nodeTag)

Map a Gmsh node tag to the current LowLevelFEM global node index.

Today this is the identity map after `_sem_check_global_numbering`. Keeping
the mapping behind a helper makes the SEM implementation ready for a future
core numbering refactor.
"""
@inline function _sem_global_node(
    P::Problem,
    nodeTag::Integer
)
    return Int(nodeTag)
end


# =============================================================================
# 1D element collection and spectral node numbering
# =============================================================================

"""
    _sem_collect_1d_elements(P)

Collect all one-dimensional domain elements belonging to `P` and cache the
local FEM-to-GLL basis transformations for each Gmsh element type.
"""
function _sem_collect_1d_elements(
    P::Problem
)
    gmsh.model.setCurrent(P.name)

    P.dim == 1 ||
        error(
            "spectralTransformation: only one-dimensional Problems " *
            "are currently supported."
        )

    nodeTags, coord, _ =
        gmsh.model.mesh.getNodes(
            -1,
            -1,
            false,
            false
        )

    _sem_check_global_numbering(
        P,
        nodeTags
    )

    nodeCoord =
        Dict{
            UInt64,
            NTuple{3,Float64}
        }()

    sizehint!(
        nodeCoord,
        length(nodeTags)
    )

    @inbounds for i in eachindex(nodeTags)
        nodeCoord[nodeTags[i]] = (
            coord[3i - 2],
            coord[3i - 1],
            coord[3i]
        )
    end

    elements =
        NamedTuple[]

    seen_elements =
        Set{UInt64}()

    orders =
        Set{Int}()

    type_cache =
        Dict{Int,Any}()

    for mat in P.material
        dimTags =
            gmsh.model.getEntitiesForPhysicalName(
                mat.phName
            )

        for (edim, etag) in dimTags
            edim == P.dim ||
                continue

            elemTypes,
            elemTags,
            elemNodeTags =
                gmsh.model.mesh.getElements(
                    edim,
                    etag
                )

            for it in eachindex(elemTypes)
                et =
                    Int(elemTypes[it])

                name,
                dim,
                p0,
                nFem0,
                ξFem0,
                nPrimary0 =
                    gmsh.model.mesh.getElementProperties(
                        et
                    )
                dim, p0, nFem0, nPrimary0 = Int.((dim, p0, nFem0, nPrimary0))

                dim == 1 ||
                    error(
                        "spectralTransformation: element \"$name\" " *
                        "is not one-dimensional."
                    )

                occursin("Line", name) ||
                    error(
                        "spectralTransformation: unsupported 1D element " *
                        "family \"$name\"."
                    )

                p =
                    Int(p0)

                nFem =
                    Int(nFem0)

                nPrimary =
                    Int(nPrimary0)

                push!(
                    orders,
                    p
                )

                if !haskey(type_cache, et)
                    ξFem =
                        Float64.(ξFem0)

                    length(ξFem) == nFem ||
                        error(
                            "spectralTransformation: invalid local node " *
                            "coordinates for element \"$name\"."
                        )

                    ξGLL, wGLL =
                        _sem_gll(p)

                    nSem =
                        length(ξGLL)

                    nSem == nFem ||
                        error(
                            "spectralTransformation: FEM and spectral " *
                            "spaces must have the same local dimension."
                        )

                    Te =
                        _sem_lagrange_matrix(
                            ξGLL,
                            ξFem
                        )

                    Re =
                        _sem_lagrange_matrix(
                            ξFem,
                            ξGLL
                        )

                    left_fem =
                        argmin(ξFem)

                    right_fem =
                        argmax(ξFem)

                    isapprox(
                        ξFem[left_fem],
                        -1.0;
                        atol=1e-12,
                        rtol=0.0
                    ) ||
                        error(
                            "spectralTransformation: could not identify " *
                            "the left endpoint of element \"$name\"."
                        )

                    isapprox(
                        ξFem[right_fem],
                        1.0;
                        atol=1e-12,
                        rtol=0.0
                    ) ||
                        error(
                            "spectralTransformation: could not identify " *
                            "the right endpoint of element \"$name\"."
                        )

                    type_cache[et] = (
                        name=name,
                        p=p,
                        nFem=nFem,
                        nSem=nSem,
                        nPrimary=nPrimary,
                        ξFem=ξFem,
                        ξGLL=ξGLL,
                        wGLL=wGLL,
                        Te=Te,
                        Re=Re,
                        left_fem=left_fem,
                        right_fem=right_fem
                    )
                end

                cache =
                    type_cache[et]

                tags =
                    elemTags[it]

                conn =
                    elemNodeTags[it]

                @inbounds for e in eachindex(tags)
                    elemTag =
                        UInt64(tags[e])

                    elemTag in seen_elements &&
                        continue

                    push!(
                        seen_elements,
                        elemTag
                    )

                    offset =
                        (e - 1) * cache.nFem

                    nodes =
                        UInt64.(
                            conn[
                                offset + 1 : offset + cache.nFem
                            ]
                        )

                    push!(
                        elements,
                        (
                            tag=elemTag,
                            et=et,
                            nodes=nodes
                        )
                    )
                end
            end
        end
    end

    isempty(elements) &&
        error(
            "spectralTransformation: no 1D domain elements found."
        )

    length(orders) == 1 ||
        error(
            "spectralTransformation: homogeneous polynomial order " *
            "is currently required; found $(sort!(collect(orders)))."
        )

    return (
        elements=elements,
        type_cache=type_cache,
        nodeCoord=nodeCoord,
        order=first(orders)
    )
end


"""
    _sem_number_spectral_nodes_1d(elements, type_cache, nodeCoord)

Construct compact global spectral-node numbering for a conforming 1D mesh.

Element endpoints are shared through their original Gmsh endpoint tags.
Interior GLL nodes are element-local. The returned physical coordinates are
computed from the original isoparametric Gmsh geometry.
"""
function _sem_number_spectral_nodes_1d(
    elements,
    type_cache,
    nodeCoord
)
    nElem =
        length(elements)

    spectral_conn =
        Vector{Vector{Int}}(
            undef,
            nElem
        )

    spectral_coordinates =
        NTuple{3,Float64}[]

    endpoint_to_spectral =
        Dict{UInt64,Int}()

    nSpectral =
        0

    for ie in 1:nElem
        elem =
            elements[ie]

        cache =
            type_cache[elem.et]

        Xfem =
            zeros(
                Float64,
                cache.nFem,
                3
            )

        for a in 1:cache.nFem
            x, y, z =
                nodeCoord[
                    elem.nodes[a]
                ]

            Xfem[a, 1] = x
            Xfem[a, 2] = y
            Xfem[a, 3] = z
        end

        Xgll =
            cache.Re * Xfem

        sconn =
            zeros(
                Int,
                cache.nSem
            )

        for a in 1:cache.nSem
            if a == 1 || a == cache.nSem
                fem_local =
                    a == 1 ?
                    cache.left_fem :
                    cache.right_fem

                endpoint_tag =
                    elem.nodes[fem_local]

                spectral_node =
                    get(
                        endpoint_to_spectral,
                        endpoint_tag,
                        0
                    )

                if spectral_node == 0
                    nSpectral += 1
                    spectral_node = nSpectral

                    endpoint_to_spectral[
                        endpoint_tag
                    ] = spectral_node

                    push!(
                        spectral_coordinates,
                        (
                            Xgll[a, 1],
                            Xgll[a, 2],
                            Xgll[a, 3]
                        )
                    )
                end

                sconn[a] =
                    spectral_node
            else
                nSpectral += 1

                sconn[a] =
                    nSpectral

                push!(
                    spectral_coordinates,
                    (
                        Xgll[a, 1],
                        Xgll[a, 2],
                        Xgll[a, 3]
                    )
                )
            end
        end

        spectral_conn[ie] =
            sconn
    end

    Xspectral =
        zeros(
            Float64,
            nSpectral,
            3
        )

    for i in 1:nSpectral
        Xspectral[i, :] .=
            spectral_coordinates[i]
    end

    return (
        connectivity=spectral_conn,
        coordinates=Xspectral,
        count=nSpectral
    )
end



# =============================================================================
# 2D quadrilateral element collection and spectral node numbering
# =============================================================================

"""
    _sem_local_to_3d(localCoord, dim, n)

Convert Gmsh reference coordinates returned by `getElementProperties` to the
`(u,v,w)` triplet layout expected by `getBasisFunctions`.
"""
function _sem_local_to_3d(
    localCoord,
    dim::Integer,
    n::Integer
)
    ξ =
        zeros(
            Float64,
            3 * Int(n)
        )

    @inbounds for a in 1:Int(n)
        for d in 1:Int(dim)
            ξ[3 * (a - 1) + d] =
                localCoord[
                    Int(dim) * (a - 1) + d
                ]
        end
    end

    return ξ
end


"""
    _sem_find_local_node_2d(ξ, η, ξ0, η0, name; atol=1e-12)

Return the local FEM node index at the requested reference coordinate.
"""
function _sem_find_local_node_2d(
    ξ,
    η,
    ξ0::Real,
    η0::Real,
    name::AbstractString;
    atol::Real=1e-12
)
    for a in eachindex(ξ)
        if isapprox(
               ξ[a],
               ξ0;
               atol=atol,
               rtol=0.0
           ) &&
           isapprox(
               η[a],
               η0;
               atol=atol,
               rtol=0.0
           )
            return a
        end
    end

    error(
        "spectralTransformation: could not identify reference point " *
        "($ξ0, $η0) in element \"$name\"."
    )
end


"""
    _sem_edge_key(a, b)

Return an orientation-independent key for a topological edge.
"""
@inline function _sem_edge_key(
    a::UInt64,
    b::UInt64
)
    return a < b ?
           (a, b) :
           (b, a)
end


"""
    _sem_distance2(a, b)

Squared Euclidean distance between two 3D coordinate tuples.
"""
@inline function _sem_distance2(
    a::NTuple{3,Float64},
    b::NTuple{3,Float64}
)
    dx = a[1] - b[1]
    dy = a[2] - b[2]
    dz = a[3] - b[3]

    return dx * dx +
           dy * dy +
           dz * dz
end


"""
    _sem_collect_2d_quad_elements(P)

Collect all two-dimensional quadrilateral domain elements belonging to `P`
and cache the local FEM-to-GLL basis transformations.

Only complete tensor-product Gmsh quadrangles are currently supported.
Triangular spectral elements are deliberately rejected with a
`not yet implemented` error.
"""
function _sem_collect_2d_quad_elements(
    P::Problem
)
    gmsh.model.setCurrent(P.name)

    P.dim == 2 ||
        error(
            "spectralTransformation: _sem_collect_2d_quad_elements " *
            "requires a two-dimensional Problem."
        )

    nodeTags, coord, _ =
        gmsh.model.mesh.getNodes(
            -1,
            -1,
            false,
            false
        )

    _sem_check_global_numbering(
        P,
        nodeTags
    )

    nodeCoord =
        Dict{
            UInt64,
            NTuple{3,Float64}
        }()

    sizehint!(
        nodeCoord,
        length(nodeTags)
    )

    @inbounds for i in eachindex(nodeTags)
        nodeCoord[nodeTags[i]] = (
            coord[3i - 2],
            coord[3i - 1],
            coord[3i]
        )
    end

    elements =
        NamedTuple[]

    seen_elements =
        Set{UInt64}()

    orders =
        Set{Int}()

    type_cache =
        Dict{Int,Any}()

    for mat in P.material
        dimTags =
            gmsh.model.getEntitiesForPhysicalName(
                mat.phName
            )

        for (edim, etag) in dimTags
            edim == P.dim ||
                continue

            elemTypes,
            elemTags,
            elemNodeTags =
                gmsh.model.mesh.getElements(
                    edim,
                    etag
                )

            for it in eachindex(elemTypes)
                et =
                    Int(elemTypes[it])

                name,
                dim,
                p0,
                nFem0,
                localFem0,
                nPrimary0 =
                    gmsh.model.mesh.getElementProperties(
                        et
                    )
                dim, p0, nFem0, nPrimary = Int.((dim, p0, nFem0, nPrimary0))

                dim == 2 ||
                    error(
                        "spectralTransformation: element \"$name\" " *
                        "is not two-dimensional."
                    )

                if occursin(
                    "Triangle",
                    name
                )
                    error(
                        "spectralTransformation: triangular spectral " *
                        "elements are not yet implemented."
                    )
                end

                (
                    occursin(
                        "Quadrangle",
                        name
                    ) ||
                    occursin(
                        "Quadrilateral",
                        name
                    )
                ) ||
                    error(
                        "spectralTransformation: unsupported 2D element " *
                        "family \"$name\". Only quadrilateral elements " *
                        "are currently supported."
                    )

                p =
                    Int(p0)

                nFem =
                    Int(nFem0)

                nPrimary =
                    Int(nPrimary0)

                push!(
                    orders,
                    p
                )

                if !haskey(type_cache, et)
                    n1 =
                        p + 1

                    nSem =
                        n1^2

                    nFem == nSem ||
                        error(
                            "spectralTransformation: 2D spectral elements " *
                            "currently require complete tensor-product " *
                            "quadrangles with (p+1)^2 nodes. Element " *
                            "\"$name\" has $nFem nodes for p=$p."
                        )

                    nPrimary == 4 ||
                        error(
                            "spectralTransformation: quadrilateral element " *
                            "\"$name\" must have four primary vertices."
                        )

                    length(localFem0) ==
                    2 * nFem ||
                        error(
                            "spectralTransformation: invalid local node " *
                            "coordinates for element \"$name\"."
                        )

                    ξFem =
                        Vector{Float64}(
                            undef,
                            nFem
                        )

                    ηFem =
                        Vector{Float64}(
                            undef,
                            nFem
                        )

                    @inbounds for a in 1:nFem
                        ξFem[a] =
                            localFem0[
                                2a - 1
                            ]

                        ηFem[a] =
                            localFem0[
                                2a
                            ]
                    end

                    ξGLL, wGLL =
                        _sem_gll(p)

                    # --------------------------------------------------
                    # Local GLL ordering:
                    #
                    #   b = (j - 1) * (p + 1) + i
                    #
                    # with ξ varying fastest.
                    # --------------------------------------------------

                    localGLL =
                        zeros(
                            Float64,
                            nSem,
                            2
                        )

                    b = 0

                    for j in 1:n1
                        for i in 1:n1
                            b += 1

                            localGLL[b, 1] =
                                ξGLL[i]

                            localGLL[b, 2] =
                                ξGLL[j]
                        end
                    end

                    # --------------------------------------------------
                    # Local prolongation:
                    #
                    #     u_FEM = Te * u_GLL
                    #
                    # Evaluate the tensor-product GLL basis at the
                    # original Gmsh FEM nodes.
                    # --------------------------------------------------

                    Lξ =
                        _sem_lagrange_matrix(
                            ξGLL,
                            ξFem
                        )

                    Lη =
                        _sem_lagrange_matrix(
                            ξGLL,
                            ηFem
                        )

                    Te =
                        zeros(
                            Float64,
                            nFem,
                            nSem
                        )

                    @inbounds for a in 1:nFem
                        b = 0

                        for j in 1:n1
                            for i in 1:n1
                                b += 1

                                Te[a, b] =
                                    Lξ[a, i] *
                                    Lη[a, j]
                            end
                        end
                    end

                    # --------------------------------------------------
                    # Local restriction:
                    #
                    #     u_GLL = Re * u_FEM
                    #
                    # Evaluate the original Gmsh Lagrange basis at the
                    # tensor-product GLL points. This keeps the
                    # implementation independent of Gmsh local node
                    # ordering.
                    # --------------------------------------------------

                    localGLL3 =
                        zeros(
                            Float64,
                            3 * nSem
                        )

                    @inbounds for a in 1:nSem
                        localGLL3[
                            3a - 2
                        ] =
                            localGLL[a, 1]

                        localGLL3[
                            3a - 1
                        ] =
                            localGLL[a, 2]
                    end

                    ncomp,
                    funR,
                    norient =
                        gmsh.model.mesh.getBasisFunctions(
                            et,
                            localGLL3,
                            "Lagrange"
                        )

                    ncomp == 1 ||
                        error(
                            "spectralTransformation: expected scalar " *
                            "Lagrange basis functions for element \"$name\"."
                        )

                    Re =
                        Matrix(
                            transpose(
                                reshape(
                                    funR,
                                    nFem,
                                    nSem
                                )
                            )
                        )

                    # Local consistency check before global assembly.
                    local_inverse_error =
                        norm(
                            Re * Te -
                            Matrix{Float64}(
                                I,
                                nSem,
                                nSem
                            ),
                            Inf
                        )

                    local_inverse_error <= 1e-9 ||
                        error(
                            "spectralTransformation: local 2D FEM/GLL " *
                            "transformations are inconsistent for element " *
                            "\"$name\"; ||Re*Te-I||∞ = " *
                            "$local_inverse_error."
                        )

                    corner_fem = (
                        mm=
                            _sem_find_local_node_2d(
                                ξFem,
                                ηFem,
                                -1.0,
                                -1.0,
                                name
                            ),
                        pm=
                            _sem_find_local_node_2d(
                                ξFem,
                                ηFem,
                                1.0,
                                -1.0,
                                name
                            ),
                        pp=
                            _sem_find_local_node_2d(
                                ξFem,
                                ηFem,
                                1.0,
                                1.0,
                                name
                            ),
                        mp=
                            _sem_find_local_node_2d(
                                ξFem,
                                ηFem,
                                -1.0,
                                1.0,
                                name
                            )
                    )

                    type_cache[et] = (
                        name=name,
                        p=p,
                        n1=n1,
                        nFem=nFem,
                        nSem=nSem,
                        nPrimary=nPrimary,
                        ξFem=ξFem,
                        ηFem=ηFem,
                        ξGLL=ξGLL,
                        wGLL=wGLL,
                        localGLL=localGLL,
                        Te=Te,
                        Re=Re,
                        corner_fem=corner_fem
                    )
                end

                cache =
                    type_cache[et]

                tags =
                    elemTags[it]

                conn =
                    elemNodeTags[it]

                @inbounds for e in eachindex(tags)
                    elemTag =
                        UInt64(tags[e])

                    elemTag in seen_elements &&
                        continue

                    push!(
                        seen_elements,
                        elemTag
                    )

                    offset =
                        (e - 1) *
                        cache.nFem

                    nodes =
                        UInt64.(
                            conn[
                                offset + 1 : offset + cache.nFem
                            ]
                        )

                    push!(
                        elements,
                        (
                            tag=elemTag,
                            et=et,
                            nodes=nodes
                        )
                    )
                end
            end
        end
    end

    isempty(elements) &&
        error(
            "spectralTransformation: no 2D quadrilateral domain " *
            "elements found."
        )

    length(orders) == 1 ||
        error(
            "spectralTransformation: homogeneous polynomial order " *
            "is currently required; found $(sort!(collect(orders)))."
        )

    return (
        elements=elements,
        type_cache=type_cache,
        nodeCoord=nodeCoord,
        order=first(orders)
    )
end


"""
    _sem_number_spectral_nodes_2d(elements, type_cache, nodeCoord)

Construct compact global spectral-node numbering for a conforming
quadrilateral mesh.

Vertices are shared by their original Gmsh corner tags. Spectral nodes on a
shared edge are identified by the orientation-independent pair of its corner
tags and by physical position. Element-interior GLL nodes remain local to the
element.

The physical GLL coordinates are obtained by isoparametric interpolation of
the original Gmsh geometry.
"""
function _sem_number_spectral_nodes_2d(
    elements,
    type_cache,
    nodeCoord
)
    nElem =
        length(elements)

    spectral_conn =
        Vector{Vector{Int}}(
            undef,
            nElem
        )

    spectral_coordinates =
        NTuple{3,Float64}[]

    vertex_to_spectral =
        Dict{
            UInt64,
            Int
        }()

    edge_to_spectral =
        Dict{
            Tuple{UInt64,UInt64},
            Vector{Int}
        }()

    # Characteristic length for coordinate matching on shared edges.
    used_nodes =
        Set{UInt64}()

    for elem in elements
        union!(
            used_nodes,
            elem.nodes
        )
    end

    xmin = Inf
    ymin = Inf
    zmin = Inf
    xmax = -Inf
    ymax = -Inf
    zmax = -Inf

    for node in used_nodes
        x, y, z =
            nodeCoord[node]

        xmin = min(xmin, x)
        ymin = min(ymin, y)
        zmin = min(zmin, z)

        xmax = max(xmax, x)
        ymax = max(ymax, y)
        zmax = max(zmax, z)
    end

    L =
        max(
            xmax - xmin,
            ymax - ymin,
            zmax - zmin
        )

    L > 0 ||
        error(
            "spectralTransformation: degenerate 2D mesh geometry."
        )

    tol =
        1e-10 * L

    tol2 =
        tol^2

    nSpectral =
        0

    for ie in 1:nElem
        elem =
            elements[ie]

        cache =
            type_cache[elem.et]

        Xfem =
            zeros(
                Float64,
                cache.nFem,
                3
            )

        for a in 1:cache.nFem
            x, y, z =
                nodeCoord[
                    elem.nodes[a]
                ]

            Xfem[a, 1] = x
            Xfem[a, 2] = y
            Xfem[a, 3] = z
        end

        Xgll =
            cache.Re *
            Xfem

        sconn =
            zeros(
                Int,
                cache.nSem
            )

        corner_tags = (
            mm=
                elem.nodes[
                    cache.corner_fem.mm
                ],
            pm=
                elem.nodes[
                    cache.corner_fem.pm
                ],
            pp=
                elem.nodes[
                    cache.corner_fem.pp
                ],
            mp=
                elem.nodes[
                    cache.corner_fem.mp
                ]
        )

        for j in 1:cache.n1
            for i in 1:cache.n1
                a =
                    (j - 1) *
                    cache.n1 +
                    i

                xgll = (
                    Xgll[a, 1],
                    Xgll[a, 2],
                    Xgll[a, 3]
                )

                on_left =
                    i == 1

                on_right =
                    i == cache.n1

                on_bottom =
                    j == 1

                on_top =
                    j == cache.n1

                spectral_node =
                    0

                # --------------------------------------------------
                # Corner
                # --------------------------------------------------

                if (on_left || on_right) &&
                   (on_bottom || on_top)

                    corner_tag =
                        if on_left &&
                           on_bottom
                            corner_tags.mm
                        elseif on_right &&
                               on_bottom
                            corner_tags.pm
                        elseif on_right &&
                               on_top
                            corner_tags.pp
                        else
                            corner_tags.mp
                        end

                    spectral_node =
                        get(
                            vertex_to_spectral,
                            corner_tag,
                            0
                        )

                    if spectral_node == 0
                        nSpectral += 1

                        spectral_node =
                            nSpectral

                        vertex_to_spectral[
                            corner_tag
                        ] =
                            spectral_node

                        push!(
                            spectral_coordinates,
                            xgll
                        )
                    end

                # --------------------------------------------------
                # Edge interior
                # --------------------------------------------------

                elseif on_left ||
                       on_right ||
                       on_bottom ||
                       on_top

                    edge_key =
                        if on_bottom
                            _sem_edge_key(
                                corner_tags.mm,
                                corner_tags.pm
                            )
                        elseif on_right
                            _sem_edge_key(
                                corner_tags.pm,
                                corner_tags.pp
                            )
                        elseif on_top
                            _sem_edge_key(
                                corner_tags.mp,
                                corner_tags.pp
                            )
                        else
                            _sem_edge_key(
                                corner_tags.mm,
                                corner_tags.mp
                            )
                        end

                    candidates =
                        get!(
                            edge_to_spectral,
                            edge_key,
                            Int[]
                        )

                    for candidate in candidates
                        if _sem_distance2(
                               spectral_coordinates[
                                   candidate
                               ],
                               xgll
                           ) <= tol2

                            spectral_node =
                                candidate

                            break
                        end
                    end

                    if spectral_node == 0
                        nSpectral += 1

                        spectral_node =
                            nSpectral

                        push!(
                            spectral_coordinates,
                            xgll
                        )

                        push!(
                            candidates,
                            spectral_node
                        )
                    end

                # --------------------------------------------------
                # Element interior
                # --------------------------------------------------

                else
                    nSpectral += 1

                    spectral_node =
                        nSpectral

                    push!(
                        spectral_coordinates,
                        xgll
                    )
                end

                sconn[a] =
                    spectral_node
            end
        end

        spectral_conn[ie] =
            sconn
    end

    Xspectral =
        zeros(
            Float64,
            nSpectral,
            3
        )

    for i in 1:nSpectral
        Xspectral[i, :] .=
            spectral_coordinates[i]
    end

    return (
        connectivity=spectral_conn,
        coordinates=Xspectral,
        count=nSpectral
    )
end


# =============================================================================
# Complete hexahedral elements
# =============================================================================

"""
    _sem_hex_type_data(element_type)

Build the local Gmsh-from-GLL and GLL-from-Gmsh interpolation matrices for a
complete hexahedron. The reference-grid permutation indexes the original
Gmsh nodes in the same tensor-product order as the GLL points.
"""
function _sem_hex_type_data(element_type::Integer)
    name, dim, p, nFem, reference_coordinates, primary = gmsh.model.mesh.getElementProperties(element_type)
    dim, p, nFem, primary = Int.((dim, p, nFem, primary))
    n = p + 1
    if dim != 3 || !startswith(name, "Hexahedron") || primary != 8 || p < 1 || nFem != n^3
        throw(ArgumentError("spectralTransformation: expected a complete tensor-product hexahedron with (p+1)^3 nodes, got $name."))
    end

    fem_to_grid = _sem_reference_permutation(name, dim, p, nFem, reference_coordinates)
    grid_to_fem = invperm(fem_to_grid)
    grid = range(-1.0, 1.0; length=n)

    ξGLL, wGLL = _sem_gll(p)
    points, _ = _sem_tensor_gll(ξGLL, wGLL, 3)
    localGLL = permutedims(reshape(points, 3, nFem))
    # Barycentric products evaluate the same Lagrange basis used by Gmsh.
    # On a high-order face, the 1D endpoint rows preserve the exact zeros
    # outside that face and avoid cancellation in 3D polynomial evaluation.
    to_fem = _sem_lagrange_matrix(ξGLL, grid)
    to_gll = _sem_lagrange_matrix(grid, ξGLL)
    Te = kron(to_fem, to_fem, to_fem)[fem_to_grid, :]
    Re = kron(to_gll, to_gll, to_gll)[:, fem_to_grid]
    inverse_error = norm(Re * Te - I, Inf)
    inverse_error <= 1e-9 ||
        error("spectralTransformation: inconsistent local FEM/GLL transformations for $name (||Re*Te-I||∞ = $inverse_error).")

    return (; p, nFem, nSem=nFem, ξGLL, wGLL, localGLL, grid_to_fem, Te, Re)
end

function _sem_collect_tensor_elements(P::Problem, element_data)
    gmsh.model.setCurrent(P.name)
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    _sem_check_global_numbering(P, node_tags)
    coordinates = Matrix{Float64}(undef, 3, P.non)
    coordinates[:, node_tags] = reshape(coords, 3, P.non)

    elements = NamedTuple{(:tag, :et, :nodes),Tuple{UInt64,Int,Vector{UInt64}}}[]
    seen = Set{UInt64}()
    type_cache = Dict{Int,NamedTuple}()
    orders = Set{Int}()
    for mat in P.material
        for (dim, entity) in gmsh.model.getEntitiesForPhysicalName(mat.phName)
            dim == P.dim || continue
            types, tags, connectivity = gmsh.model.mesh.getElements(dim, entity)
            for i in eachindex(types)
                isempty(tags[i]) && continue
                et = Int(types[i])
                cache = get!(type_cache, et) do
                    element_data(et)
                end
                push!(orders, cache.p)
                for (e, tag) in enumerate(tags[i])
                    tag in seen && continue
                    push!(seen, tag)
                    offset = (e - 1) * cache.nFem
                    nodes = connectivity[i][offset + 1 : offset + cache.nFem]
                    push!(elements, (; tag, et, nodes))
                end
            end
        end
    end
    isempty(elements) && error("spectralTransformation: no tensor-product domain elements found.")
    length(orders) == 1 || error("spectralTransformation: homogeneous polynomial order is required, found $(sort!(collect(orders))).")
    return (; elements, type_cache, coordinates)
end

function _sem_coordinate_tolerance(coords)
    span = maximum(maximum(coords; dims=2) .- minimum(coords; dims=2))
    return max(1e-10 * span, 64eps(Float64) * maximum(abs, coords))
end

"""
    _sem_number_spectral_nodes_3d(P, data)

Number the GLL lattice using the Gmsh node at the same reference-grid index
as a topological identifier. On a conforming face or edge the two elements'
reference coordinates differ by an axis permutation and reflections. Those
operations act on the two grids by the same reindexing. Geometry is evaluated
with the original high-order Lagrange map at the GLL positions.
"""
function _sem_number_spectral_nodes_3d(P::Problem, data)
    node_ids = zeros(Int, P.non)
    connectivity = Vector{Vector{Int}}(undef, length(data.elements))
    coordinates = Matrix{Float64}(undef, P.non, 3)
    coords = data.coordinates
    tolerance = _sem_coordinate_tolerance(coords)
    count = 0

    for (e, elem) in enumerate(data.elements)
        cache = data.type_cache[elem.et]
        positions = coords[:, elem.nodes] * transpose(cache.Re)
        conn = Vector{Int}(undef, cache.nSem)
        for q in 1:cache.nSem
            anchor = _sem_global_node(P, elem.nodes[cache.grid_to_fem[q]])
            id = node_ids[anchor]
            point = view(positions, :, q)
            if id == 0
                count += 1
                id = count
                node_ids[anchor] = id
                coordinates[id, :] .= point
            elseif !isapprox(view(coordinates, id, :), point; atol=tolerance, rtol=0)
                error("spectralTransformation: inconsistent GLL position for shared Gmsh node $anchor on hexahedron $(elem.tag). Check the shared face or edge geometry.")
            end
            conn[q] = id
        end
        connectivity[e] = conn
    end
    return (; connectivity, coordinates=coordinates[1:count, :], count)
end


# =============================================================================
# Reduced-order spectral basis on the original high-order mesh
# =============================================================================

function _sem_reduced_type_data(element_type)
    (; dim, p, nn, fem_to_grid) = _sem_grid_data(element_type)
    p > 1 || throw(ArgumentError("Reduced spectral fields require mesh order greater than one."))
    q = p - 1
    ξGLL, wGLL = _sem_gll(q)
    grid = range(-1.0, 1.0; length=p+1)
    to_fem = _sem_lagrange_matrix(ξGLL, grid)
    to_gll = _sem_lagrange_matrix(grid, ξGLL)
    Te = _sem_tensor_interpolant(to_fem, dim)[fem_to_grid, :]
    Re = _sem_tensor_interpolant(to_gll, dim)[:, fem_to_grid]
    points, _ = _sem_tensor_gll(ξGLL, wGLL, dim)
    localGLL = permutedims(reshape(points, 3, :))[:, 1:dim]

    # Assign integer corner weights from the rank of each GLL point along
    # every axis. These weights encode the point's index on its edge or face;
    # cube symmetries permute the corners and their weights together.
    corners = CartesianIndices(ntuple(_ -> 2, dim))
    high_grid = LinearIndices(ntuple(_ -> p+1, dim))
    grid_to_fem = invperm(fem_to_grid)
    low_grid = CartesianIndices(ntuple(_ -> q+1, dim))
    stencils = map(vec(collect(low_grid))) do index
        stencil = Tuple{Int,Int}[]
        all(i -> 1 < i < q+1, Tuple(index)) && return stencil
        for corner in corners
            weight = prod(d -> corner[d] == 1 ? q+1-index[d] : index[d]-1, 1:dim)
            iszero(weight) && continue
            vertex = high_grid[ntuple(d -> corner[d] == 1 ? 1 : p+1, dim)...]
            push!(stencil, (grid_to_fem[vertex], weight))
        end
        return stencil
    end
    return (; p, nFem=nn, nSem=length(low_grid), ξGLL, wGLL, localGLL, Te, Re, stencils)
end

function _sem_number_reduced_nodes(P::Problem, data)
    ids = Dict{NTuple{4,Tuple{UInt64,Int}},Int}()
    connectivity = Vector{Vector{Int}}(undef, length(data.elements))
    coordinates = Matrix{Float64}(undef, P.non, 3)
    tolerance = _sem_coordinate_tolerance(data.coordinates)
    count = 0

    for (e, elem) in enumerate(data.elements)
        cache = data.type_cache[elem.et]
        positions = data.coordinates[:, elem.nodes] * transpose(cache.Re)
        conn = Vector{Int}(undef, cache.nSem)
        for (q, stencil) in enumerate(cache.stencils)
            # Cell interiors are local. Shared keys refer only to vertices
            # on the vertex, edge or face supporting this sample.
            id = if isempty(stencil)
                count + 1
            else
                weighted_tags = sort!([(elem.nodes[a], weight) for (a, weight) in stencil])
                key = ntuple(i -> i <= length(weighted_tags) ? weighted_tags[i] : (UInt64(0), 0), 4)
                get!(ids, key, count + 1)
            end
            point = view(positions, :, q)
            if id > count
                count = id
                coordinates[id, :] .= point
            elseif !isapprox(view(coordinates, id, :), point; atol=tolerance, rtol=0)
                error("spectralTransformation: inconsistent geometry at a shared reduced GLL point on element $(elem.tag).")
            end
            conn[q] = id
        end
        connectivity[e] = conn
    end
    return (; connectivity, coordinates=coordinates[1:count, :], count)
end

# =============================================================================
# Cached spectral approximation data
# =============================================================================

"""
    SpectralData

Basis-specific metadata cached by a spectral [`Problem`](@ref). The large
solver transformations themselves are stored once in `P.approximation.T` and
`P.approximation.R`; this object keeps the GLL topology for diagnostics.
"""
struct SpectralData
    dimension::Int
    order::Int
    ξ_gll::Vector{Float64}
    w_gll::Vector{Float64}
    local_gll_coordinates::Matrix{Float64}
    spectral_coordinates::Matrix{Float64}
    spectral_connectivity::Vector{Vector{Int}}
    element_tags::Vector{UInt64}
    active_dofs::Vector{Int}
    global_dofs::Int
    spectral_dofs::Int
end

function _sem_prepare_spectral_mesh(P::Problem)
    if P.reducedOrder
        data = _sem_collect_tensor_elements(P, _sem_reduced_type_data)
        return data, _sem_number_reduced_nodes(P, data)

    elseif P.dim == 1
        data = _sem_collect_1d_elements(P)
        numbered = _sem_number_spectral_nodes_1d(
            data.elements,
            data.type_cache,
            data.nodeCoord
        )
        return data, numbered

    elseif P.dim == 2
        data = _sem_collect_2d_quad_elements(P)
        numbered = _sem_number_spectral_nodes_2d(
            data.elements,
            data.type_cache,
            data.nodeCoord
        )
        return data, numbered

    elseif P.dim == 3
        data = _sem_collect_tensor_elements(P, _sem_hex_type_data)
        return data, _sem_number_spectral_nodes_3d(P, data)

    else
        error(
            "spectralTransformation: dimension $(P.dim) is not yet " *
            "implemented. Supported dimensions are 1, 2 and 3."
        )
    end
end

function _sem_active_rows(T::SparseMatrixCSC{Float64,Int})
    represented = falses(size(T, 1))

    @inbounds for row in T.rowval
        represented[row] = true
    end

    return findall(represented)
end

function _sem_inverse_error(T, R)
    n = size(T, 2)
    Isem = spdiagm(0 => ones(Float64, n))
    return norm(R * T - Isem, Inf)
end

# If the Gmsh representative map acts as a simple identification in GLL
# coordinates, retain those coordinates. This preserves collocated mass on
# matching periodic traces and single-master faces. Otherwise the shared MPC
# elimination imposes the full nodal constraints on the spectral coordinates.
function _sem_identify_mpc_dofs(T, R, constraints)
    Gt = sparse(transpose(R * T))
    indices, values = rowvals(Gt), nonzeros(Gt)
    dofs = collect(axes(T, 2))
    representative = similar(dofs)
    tol = 100eps(Float64)
    for j in dofs
        root = 0
        for k in nzrange(Gt, j)
            v = values[k]
            abs(v) <= tol && continue
            (root == 0 && abs(v-1) <= tol) || return nothing
            root = indices[k]
        end
        root != 0 || return nothing
        representative[j] = root
    end
    representative[representative] == representative || return nothing
    keep = findall(j -> representative[j] == j, dofs)
    columns = zeros(Int, length(dofs))
    columns[keep] .= eachindex(keep)
    E = sparse(dofs, columns[representative], ones(length(dofs)), length(dofs), length(keep))
    Tc = T * E
    slave, master = first.(constraints), last.(constraints)
    norm(Tc[slave, :] - Tc[master, :], Inf) <= tol || return nothing
    return Tc, R[keep, :]
end

# Complete the usual restriction of whole Dirichlet traces when a prescribed
# Gmsh value also depends on free GLL coordinates. Replace one free coordinate
# by that physical nodal value; the change of coordinates is invertible.
function _sem_dirichlet_basis(T, R, fixed, spectral_fixed)
    isempty(spectral_fixed) && return T, R, Int[]
    free, fixed_r, _ = reduced_bc_data(R, fixed, spzeros(size(R, 2)))
    rows, _, values = findnz(T[spectral_fixed, free])
    tol = 100eps(Float64)
    pending = spectral_fixed[unique(rows[abs.(values) .> tol])]
    available = trues(size(T, 2))
    available[fixed_r] .= false
    n = size(T, 2)

    for dof in pending
        indices, coefficients = findnz(T[dof, :])
        k = argmax([available[j] ? abs(c) : 0.0 for (j, c) in zip(indices, coefficients)])
        pivot, cp = indices[k], coefficients[k]
        available[pivot] && abs(cp) > tol || continue
        # x[pivot] = (u[dof] - sum(c[j]*x[j], j != pivot)) / cp.
        E = spdiagm(0 => ones(n))
        E[pivot, indices] = -coefficients / cp
        E[pivot, pivot] = inv(cp)
        T = T * E
        Rnew = copy(R)
        Rnew[pivot, :] = sparsevec([dof], [1.0], size(R, 2))
        R = Rnew
        available[pivot] = false
    end
    return T, R, pending
end

function _sem_check_dirichlet(T, fixed_r, Dr, rows, D)
    isempty(rows) && return nothing
    actual = T[rows, fixed_r] * Dr
    all(isapprox.(actual, D; atol=1e-11, rtol=1e-9)) ||
        throw(ArgumentError("The prescribed nodal values are incompatible with the spectral approximation and constraints."))
    return nothing
end

# A congruence with the Gmsh/GLL interpolation matrices can leave roundoff
# entries in a collocated mass. Use the existing diagonal transient solve
# only when every coupling is negligible relative to the two nodal masses.
function _sem_mass_storage(M::SparseMatrixCSC)
    isdiag(M) && return M
    d = Vector(diag(M))
    all(x -> isfinite(x) && x > 0, d) || return M
    scale = sqrt.(d)
    rows, values = rowvals(M), nonzeros(M)
    tol = 128eps(Float64)
    for j in axes(M, 2), k in nzrange(M, j)
        i = rows[k]
        i == j && continue
        abs(values[k]) <= tol * scale[i] * scale[j] || return M
    end
    return spdiagm(0 => d)
end

function _build_spectral_approximation(
    P::Problem;
    check::Bool=false
)
    data, numbered = _sem_prepare_spectral_mesh(P)
    T, R = _sem_transformation_matrices(P, data, numbered)

    active = sort!(unique(Int.(allDoFs(P))))
    represented = _sem_active_rows(T)
    issubset(represented, active) ||
        error(
            "spectralTransformation: represented global DOFs are outside allDoFs(P)."
        )
    # Lower-dimensional material groups can contribute independent remote
    # reference nodes. Keep their nodal components as identity coordinates.
    extra = setdiff(active, represented)
    T, R = _append_independent_dofs(T, R, extra)
    coordinates = numbered.coordinates
    if !isempty(extra)
        nodes = unique(cld.(extra, P.pdim))
        xyz = [first(gmsh.model.mesh.getNode(node)) for node in nodes]
        coordinates = vcat(coordinates, permutedims(hcat(xyz...)))
    end

    inverse_error = check ? _sem_inverse_error(T, R) : nothing

    inverse_error === nothing || inverse_error <= 1e-10 ||
        error(
            "spectralTransformation: R*T differs from identity; " *
            "||R*T-I||∞ = $inverse_error."
        )

    first_cache = data.type_cache[data.elements[1].et]

    local_gll =
        P.dim == 1 ?
        reshape(copy(first_cache.ξGLL), :, 1) :
        copy(first_cache.localGLL)

    spectral_data = SpectralData(
        P.dim,
        length(first_cache.ξGLL) - 1,
        copy(first_cache.ξGLL),
        copy(first_cache.wGLL),
        local_gll,
        coordinates,
        numbered.connectivity,
        UInt64[elem.tag for elem in data.elements],
        active,
        ndofs(P),
        size(T, 2)
    )

    return T, R, spectral_data, inverse_error
end

"""
    _initialize_spectral_approximation!(P)

Build the spectral transformation and metadata once and store them in the
mutable approximation cache owned by `P`.
"""
function _initialize_spectral_approximation!(P::Problem)
    P.basis === :spectral ||
        error("Internal error: spectral cache requested for a non-spectral Problem.")

    T, R, metadata, _ = _build_spectral_approximation(P)

    P.approximation.T = T
    P.approximation.R = R
    P.approximation.metadata = metadata

    return P.approximation
end

function _spectral_data(P::Problem)
    data = _ensure_approximation_data!(P)

    data.metadata isa SpectralData ||
        error("Spectral metadata is not available for this Problem.")

    return data.metadata
end

function _spectral_details(
    P::Problem,
    data::SpectralData;
    inverse_error=nothing
)
    return (
        T=P.approximation.T,
        R=P.approximation.R,
        dimension=data.dimension,
        order=data.order,
        ξ_gll=data.ξ_gll,
        w_gll=data.w_gll,
        local_gll_coordinates=data.local_gll_coordinates,
        spectral_coordinates=data.spectral_coordinates,
        spectral_connectivity=data.spectral_connectivity,
        element_tags=data.element_tags,
        active_dofs=data.active_dofs,
        global_dofs=data.global_dofs,
        spectral_dofs=data.spectral_dofs,
        inverse_error=inverse_error
    )
end

# =============================================================================
# Public transformation
# =============================================================================

"""
    spectralTransformation(P::Problem; details=false, check=false)

Return a Legendre-Gauss-Lobatto spectral basis transformation for `P`.

For `basis=:spectral`, the transformation and spectral mesh metadata are built
when the `Problem` is initialized and reused here. The ordinary
LowLevelFEM/Gmsh Lagrange representation remains the global storage space:

    u_global = T * u_spectral
    u_spectral = R * u_global

and an assembled system is projected as

    K_spectral = T' * K * T
    f_spectral = T' * f

The transformation matrices are assembled directly in CSC format; no global
`Dict{Tuple{Int,Int},...}` or I/J/V sparse construction is used.

# Current limitations

- 1D `Line` and complete tensor-product 2D `Quadrangle` and 3D `Hexahedron`
  elements are supported,
- all domain elements must have the same polynomial order,
- `reducedOrder=true` requires mesh order at least two and uses the next lower
  GLL interpolation order on the original mesh.

Independent reference nodes included in the field retain their original
coordinates. The solver applies MPCs to the Gmsh nodal values reconstructed by
this intrinsic basis transformation.

# Keyword arguments

- `details=false`: return only `(T, R)`.
- `details=true`: return a named tuple with cached transformation and spectral
  mesh information. `order` is the interpolation degree of this field.
- `check=false`: if `true`, verify `R*T ≈ I`.

Calling `spectralTransformation` on a non-spectral `Problem` remains supported
as an explicit diagnostic utility; in that case the result is built on demand
and is not cached in the `Problem`.
"""
function spectralTransformation(
    P::Problem;
    details::Bool=false,
    check::Bool=false
)
    if P.basis === :spectral
        cache = _ensure_approximation_data!(P)
        metadata = _spectral_data(P)

        inverse_error = check ?
            _sem_inverse_error(cache.T, cache.R) :
            nothing

        inverse_error === nothing || inverse_error <= 1e-9 ||
            error(
                "spectralTransformation: R*T differs from identity; " *
                "||R*T-I||∞ = $inverse_error."
            )

        return details ?
            _spectral_details(
                P,
                metadata;
                inverse_error=inverse_error
            ) :
            (cache.T, cache.R)
    end

    T, R, metadata, inverse_error =
        _build_spectral_approximation(P; check=check)

    if !details
        return T, R
    end

    return (
        T=T,
        R=R,
        dimension=metadata.dimension,
        order=metadata.order,
        ξ_gll=metadata.ξ_gll,
        w_gll=metadata.w_gll,
        local_gll_coordinates=metadata.local_gll_coordinates,
        spectral_coordinates=metadata.spectral_coordinates,
        spectral_connectivity=metadata.spectral_connectivity,
        element_tags=metadata.element_tags,
        active_dofs=metadata.active_dofs,
        global_dofs=metadata.global_dofs,
        spectral_dofs=metadata.spectral_dofs,
        inverse_error=inverse_error
    )
end


# =============================================================================
# GLL quadrature for the shared weak-form assemblers
# =============================================================================

"""
    _sem_gll_quadrature(element_type, order)

Return the tensor-product GLL rule with `order + 1` points per axis. The first
reference coordinate varies fastest, as in the local spectral connectivity.
Points use Gmsh's three-coordinate layout. A point element has unit measure.
"""
function _sem_gll_quadrature(element_type::Integer, order::Integer)
    name, dim, _, nodes, _, primary = gmsh.model.mesh.getElementProperties(element_type)
    dim, primary = Int.((dim, primary))
    dim == 0 && return (zeros(3), [1.0])
    if !(1 <= dim <= 3 && primary == 2^dim && nodes == (order + 1)^dim)
        throw(ArgumentError("GLL quadrature requires complete tensor-product elements, got $name."))
    end

    ξ, w = _sem_gll(order)
    return _sem_tensor_gll(ξ, w, dim)
end

function _sem_tensor_gll(ξ, w, dim)
    indices = CartesianIndices(ntuple(_ -> length(ξ), dim))
    points = zeros(3 * length(indices))
    weights = ones(length(indices))
    for (q, index) in enumerate(indices), d in 1:dim
        points[3(q - 1) + d] = ξ[index[d]]
        weights[q] *= w[index[d]]
    end
    return points, weights
end


# =============================================================================
# Elementwise GLL samples
# =============================================================================

function _sem_reference_permutation(name, dim, p, nn, coordinates)
    dim == 0 && return [1]
    n = p + 1
    grid = range(-1.0, 1.0; length=n)
    reference = reshape(coordinates, dim, nn)
    ranks = round.(Int, (reference .+ 1) .* (p / 2)) .+ 1
    if !all(i -> 1 <= i <= n, ranks) || !isapprox(reference, grid[ranks]; atol=1e-12, rtol=0)
        throw(ArgumentError("GLL sampling: $name does not use a complete equispaced reference grid."))
    end
    linear = LinearIndices(ntuple(_ -> n, dim))
    perm = [linear[Tuple(view(ranks, :, a))...] for a in 1:nn]
    isperm(perm) || throw(ArgumentError("GLL sampling: $name has duplicate reference grid nodes."))
    return perm
end

function _sem_grid_data(et)
    name, dim, p, nn, coordinates, primary = gmsh.model.mesh.getElementProperties(et)
    dim, p, nn, primary = Int.((dim, p, nn, primary))
    if !(dim == 0 || (1 <= dim <= 3 && p >= 1 && primary == 2^dim && nn == (p+1)^dim))
        throw(ArgumentError("GLL sampling requires a complete tensor-product element, got $name."))
    end
    return (; dim, p, nn, fem_to_grid=_sem_reference_permutation(name, dim, p, nn, coordinates))
end

_sem_tensor_interpolant(B, dim) = dim == 1 ? B : dim == 2 ? kron(B, B) : kron(B, B, B)

function _sem_sample_matrix(et, sampling)
    (; dim, p, fem_to_grid) = _sem_grid_data(et)
    dim == 0 && return ones(1,1)
    ξ, _ = _sem_gll(p)
    grid = range(-1.0, 1.0; length=p+1)
    to_gll = sampling === :gll
    B = to_gll ? _sem_lagrange_matrix(grid, ξ) : _sem_lagrange_matrix(ξ, grid)
    product = _sem_tensor_interpolant(B, dim)
    return to_gll ? product[:, fem_to_grid] : product[fem_to_grid, :]
end

function _sem_apply_sampling(values, M, components)
    size(values, 1) == size(M, 2)*components ||
        throw(DimensionMismatch("GLL sampling: element block size does not match the mesh element."))
    out = Matrix{Float64}(undef, size(M, 1)*components, size(values, 2))
    for i in 1:components
        mul!(view(out, i:components:size(out,1), :), M, view(values, i:components:size(values,1), :))
    end
    return out
end

function _sem_convert_sampling(f::_SampledField, sampling)
    gmsh.model.setCurrent(f.model.name)
    matrices = Dict{Int,Matrix{Float64}}()
    ncomp = _field_components(f)
    A = map(f.numElem, f.A) do tag, values
        et = first(gmsh.model.mesh.getElement(tag))
        M = get!(matrices, et) do
            _sem_sample_matrix(et, sampling)
        end
        _sem_apply_sampling(values, M, ncomp)
    end
    return typeof(f)(A, [;;], f.t, f.numElem, f.nsteps, f.type, f.model, f.kind, sampling)
end

@inline function _gll_defined_value(f::Function, x,y,z,t)
    return applicable(f, x,y,z,t) ? f(x,y,z,t) : f(x,y,z)
end
@inline _gll_defined_value(c::Number, x,y,z,t) = c
@inline _gll_defined_value(::Nothing, x,y,z,t) = 0.0

function _gll_defined_field(T, problem, data, keys, layout, times)
    definitions = map(data) do definition
        values = map(key -> get(definition.values, key, nothing), keys)
        evaluate(x,y,z,t) = map(f -> _gll_defined_value(f,x,y,z,t), values)
        return definition.phName, evaluate
    end
    return _gll_sample_field(T, problem, definitions, length(keys), layout, times)
end

function _gll_sample_field(T, problem, definitions, ncomp, layout, times)
    gmsh.model.setCurrent(problem.name)
    blocks = Matrix{Float64}[]
    tags = Int[]
    for (group, evaluate) in definitions
        for (dim, entity) in gmsh.model.getEntitiesForPhysicalName(group)
            types, elem_tags, _ = gmsh.model.mesh.getElements(dim, entity)
            for i in eachindex(types)
                isempty(elem_tags[i]) && continue
                et = types[i]
                _, _, order, _, _, _ = gmsh.model.mesh.getElementProperties(et)
                order = Int(order)
                points, weights = _sem_gll_quadrature(et, order)
                _, _, xyz = gmsh.model.mesh.getJacobians(et, points, entity)
                nq = length(weights)
                for (e, tag) in enumerate(elem_tags[i])
                    block = Matrix{Float64}(undef, ncomp*nq, length(times))
                    for q in 1:nq
                        j = 3*((e-1)*nq+q)
                        for k in eachindex(times)
                            value = evaluate(xyz[j-2], xyz[j-1], xyz[j], times[k])
                            length(value) == ncomp || throw(DimensionMismatch("GLL field initializer returned the wrong number of components."))
                            block[ncomp*(q-1)+1:ncomp*q,k] .= value
                        end
                    end
                    push!(blocks, block)
                    push!(tags, tag)
                end
            end
        end
    end
    allunique(tags) || throw(ArgumentError("GLL field initializer selected an element more than once."))
    return T(blocks, [;;], times, tags, length(times), layout, problem, :field, :gll)
end

# Derivatives of the GLL cardinal basis at the GLL grid. The geometry
# Jacobians are still evaluated using the original Gmsh geometry map.
function _sem_gll_calculus(et)
    (; dim, p, nn) = _sem_grid_data(et)
    dim == 0 && return zeros(3), zeros(3,1), Diagonal([1.0])
    ξ, w = _sem_gll(p)
    bary = _sem_barycentric_weights(ξ)
    D = zeros(length(ξ), length(ξ))
    for i in eachindex(ξ), j in eachindex(ξ)
        i == j && continue
        D[i,j] = bary[j] / (bary[i] * (ξ[i] - ξ[j]))
        D[i,i] -= D[i,j]
    end
    lattice = CartesianIndices(ntuple(_ -> length(ξ), dim))
    linear = LinearIndices(lattice)
    grad = zeros(3nn, nn)
    for (k, q) in enumerate(lattice), d in 1:dim, j in eachindex(ξ)
        a = linear[ntuple(i -> i == d ? j : q[i], dim)...]
        grad[3*(a-1)+d,k] = D[q[d],j]
    end
    points, _ = _sem_tensor_gll(ξ,w,dim)
    return points, grad, Diagonal(ones(nn))
end

function _probe_gll(f::_SampledField, x, y, z, step)
    gmsh.model.setCurrent(f.model.name)
    isempty(f.numElem) && throw(ArgumentError("probe: the GLL field has no elements."))
    field_dim = gmsh.model.mesh.getElement(first(f.numElem))[3]
    tag, et, _, u, v, w = gmsh.model.mesh.getElementByCoordinates(x,y,z,field_dim,false)
    index = _probe_element_index(f, tag)
    (; dim, p, nn) = _sem_grid_data(et)
    values = reshape(view(f.A[index], :, step), _field_components(f), nn)
    result = if dim == 0
        copy(view(values, :, 1))
    else
        ξ, _ = _sem_gll(p)
        coordinates = (u,v,w)
        basis = ntuple(d -> vec(_sem_lagrange_matrix(ξ, [coordinates[d]])), dim)
        weight = dim == 1 ? basis[1] : kron(reverse(basis)...)
        values * weight
    end
    result = round.(result; digits=10)
    return f isa ScalarField ? only(result) : f isa TensorField ? reshape(result, 3, 3) : result
end
