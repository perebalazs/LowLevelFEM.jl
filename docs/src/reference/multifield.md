# Weak Forms, Operators and Multifield Assembly

```@meta
CurrentModule = LowLevelFEM
```

Weak-form DSL and multifield assembly interface.

## Operator size and component ordering

This section summarizes the output size and component ordering of the basic
differential operators used by the weak-form DSL.

All operator vectors are written in the order used internally by LowLevelFEM.

---

## Scalar fields

Let

```math
p = p(x,y,z)
```

be a scalar field.

| Dimension | Operator  | Size | Component ordering |
| ---------:| --------- | ----:| ------------------ |
| 1D        | `Grad(P)` | `1`  | `[p,x]`            |
| 2D        | `Grad(P)` | `2`  | `[p,x, p,y]`       |
| 3D        | `Grad(P)` | `3`  | `[p,x, p,y, p,z]`  |
| 1D/2D/3D  | `Id(P)`   | `1`  | `[p]`              |

For scalar fields in 2D/3D, use `Grad` rather than `Div`, `Curl` or
`SymGrad`. With `dim=pdim=1`, `Div` and `SymGrad` reduce to the single
axial derivative; `Curl` has no supported 1D interpretation.

---

## Vector fields

Let

```math
u =
\begin{bmatrix}
u_x \\
u_y \\
u_z
\end{bmatrix}
```

be a vector field. In 2D, only `ux` and `uy` are present.

---

## `Grad(Pu)` for vector fields

`Grad(Pu)` returns the full displacement gradient in component-major ordering.

### 2D vector field

```math
u =
\begin{bmatrix}
u_x \\
u_y
\end{bmatrix}
```

| Operator   | Size | Component ordering         |
| ---------- | ----:| -------------------------- |
| `Grad(Pu)` | `4`  | `[ux,x, ux,y, uy,x, uy,y]` |

Equivalent matrix form:

```math
\nabla u =
\begin{bmatrix}
u_{x,x} & u_{x,y} \\
u_{y,x} & u_{y,y}
\end{bmatrix}
```

Flattened as:

```math
[u_{x,x}, u_{x,y}, u_{y,x}, u_{y,y}]
```

### 3D vector field

| Operator   | Size | Component ordering                                       |
| ---------- | ----:| -------------------------------------------------------- |
| `Grad(Pu)` | `9`  | `[ux,x, ux,y, ux,z, uy,x, uy,y, uy,z, uz,x, uz,y, uz,z]` |

Equivalent matrix form:

```math
\nabla u =
\begin{bmatrix}
u_{x,x} & u_{x,y} & u_{x,z} \\
u_{y,x} & u_{y,y} & u_{y,z} \\
u_{z,x} & u_{z,y} & u_{z,z}
\end{bmatrix}
```

Flattened as:

```math
[u_{x,x}, u_{x,y}, u_{x,z},
 u_{y,x}, u_{y,y}, u_{y,z},
 u_{z,x}, u_{z,y}, u_{z,z}]
```

---

## `SymGrad(Pu)` for vector fields

`SymGrad(Pu)` returns the engineering strain vector.

### 2D vector field

| Operator      | Size | Component ordering |
| ------------- | ----:| ------------------ |
| `SymGrad(Pu)` | `3`  | `[εxx, εyy, γxy]`  |

Explicitly:

```math
\operatorname{SymGrad}(u) =
\begin{bmatrix}
u_{x,x} \\
u_{y,y} \\
u_{x,y} + u_{y,x}
\end{bmatrix}
```

### 3D vector field

| Operator      | Size | Component ordering               |
| ------------- | ----:| -------------------------------- |
| `SymGrad(Pu)` | `6`  | `[εxx, εyy, εzz, γxy, γyz, γzx]` |

Explicitly:

```math
\operatorname{SymGrad}(u) =
\begin{bmatrix}
u_{x,x} \\
u_{y,y} \\
u_{z,z} \\
u_{x,y} + u_{y,x} \\
u_{y,z} + u_{z,y} \\
u_{z,x} + u_{x,z}
\end{bmatrix}
```

The shear components are engineering shear strains.

---

## `Div(Pu)` for vector fields

| Dimension | Operator  | Size | Component ordering     |
| ---------:| --------- | ----:| ---------------------- |
| 2D        | `Div(Pu)` | `1`  | `[ux,x + uy,y]`        |
| 3D        | `Div(Pu)` | `1`  | `[ux,x + uy,y + uz,z]` |

---

## `Curl(Pu)` for vector fields

### 2D vector field

| Operator   | Size | Component ordering |
| ---------- | ----:| ------------------ |
| `Curl(Pu)` | `1`  | `[uy,x - ux,y]`    |

### 3D vector field

| Operator   | Size | Component ordering                        |
| ---------- | ----:| ----------------------------------------- |
| `Curl(Pu)` | `3`  | `[uz,y - uy,z, ux,z - uz,x, uy,x - ux,y]` |

That is:

```math
\nabla \times u =
\begin{bmatrix}
u_{z,y} - u_{y,z} \\
u_{x,z} - u_{z,x} \\
u_{y,x} - u_{x,y}
\end{bmatrix}
```

---

## Tensor fields

A second-order tensor field is stored as a full `3×3` tensor, even in many
2D workflows.

The internal tensor component ordering is column-major:

```math
T =
\begin{bmatrix}
T_{11} & T_{12} & T_{13} \\
T_{21} & T_{22} & T_{23} \\
T_{31} & T_{32} & T_{33}
\end{bmatrix}
```

stored as:

```math
[T_{11}, T_{21}, T_{31},
 T_{12}, T_{22}, T_{32},
 T_{13}, T_{23}, T_{33}]
```

| Stored index | Tensor component |
| ------------:| ---------------- |
| `1`          | `T11`            |
| `2`          | `T21`            |
| `3`          | `T31`            |
| `4`          | `T12`            |
| `5`          | `T22`            |
| `6`          | `T32`            |
| `7`          | `T13`            |
| `8`          | `T23`            |
| `9`          | `T33`            |

---

## `TensorDiv(P)` for tensor fields

Let `T` be a second-order tensor field.

| Dimension | Operator       | Size | Component ordering                                                      |
| ---------:| -------------- | ----:| ----------------------------------------------------------------------- |
| 2D        | `TensorDiv(P)` | `2`  | `[T11,x + T12,y, T21,x + T22,y]`                                        |
| 3D        | `TensorDiv(P)` | `3`  | `[T11,x + T12,y + T13,z, T21,x + T22,y + T23,z, T31,x + T32,y + T33,z]` |

In index notation:

```math
(\operatorname{div} T)_i =
\frac{\partial T_{ij}}{\partial x_j}
```

---

## Voigt convention

LowLevelFEM uses the following 3D Voigt ordering for symmetric second-order
tensors:

```math
[xx, yy, zz, xy, yz, zx]
```

That is:

| Voigt index | Component |
| -----------:| --------- |
| `1`         | `xx`      |
| `2`         | `yy`      |
| `3`         | `zz`      |
| `4`         | `xy`      |
| `5`         | `yz`      |
| `6`         | `zx`      |

For stress-like tensors:

```math
[S_{xx}, S_{yy}, S_{zz}, S_{xy}, S_{yz}, S_{zx}]
```

For engineering strain-like vectors:

```math
[\varepsilon_{xx}, \varepsilon_{yy}, \varepsilon_{zz},
 \gamma_{xy}, \gamma_{yz}, \gamma_{zx}]
```

where

```math
\gamma_{xy} = 2\varepsilon_{xy}
```

and similarly for the other shear components.

---

## Useful nonlinear 2D mapping

For large-displacement 2D formulations embedded in 3D tensor notation,
`Grad(Pu)` has four components:

```math
[u_{x,x}, u_{x,y}, u_{y,x}, u_{y,y}]
```

The variation of the Green-Lagrange strain can be written as

```math
\delta E_\mathrm{voigt} = A(F) \, \nabla \delta u
```

with the 3D Voigt ordering

```math
[xx, yy, zz, xy, yz, zx]
```

and

```math
F =
\begin{bmatrix}
F_{11} & F_{12} & 0 \\
F_{21} & F_{22} & 0 \\
0      & 0      & F_{33}
\end{bmatrix}.
```

Then

```math
A(F) =
\begin{bmatrix}
F_{11} & 0      & F_{21} & 0      \\
0      & F_{12} & 0      & F_{22} \\
0      & 0      & 0      & 0      \\
F_{12} & F_{11} & F_{22} & F_{21} \\
0      & 0      & 0      & 0      \\
0      & 0      & 0      & 0
\end{bmatrix}.
```

Thus the material tangent contribution can be assembled as:

```julia
Kmat = ∫(Grad(Pu) ⋅ A' ⋅ D ⋅ A ⋅ Grad(Pu); Ω="body")
```

with dimensions:

| Quantity   | Size  |
| ---------- | -----:|
| `Grad(Pu)` | `4`   |
| `A`        | `6×4` |
| `D`        | `6×6` |
| `A'`       | `4×6` |

---

## 2D restriction matrix

For extracting the in-plane components `[xx, yy, xy]` from the 3D Voigt vector
`[xx, yy, zz, xy, yz, zx]`, use:

```math
R =
\begin{bmatrix}
1 & 0 & 0 \\
0 & 1 & 0 \\
0 & 0 & 0 \\
0 & 0 & 1 \\
0 & 0 & 0 \\
0 & 0 & 0
\end{bmatrix}.
```

Then:

```math
D_{2D} = R^T D R
```

and

```math
S_{2D} = R^T S_\mathrm{voigt}.
```

The corresponding 2D material tangent contribution is:

```julia
A2 = R' * A
D2 = R' * D * R

Kmat = ∫(Grad(Pu) ⋅ A2' ⋅ D2 ⋅ A2 ⋅ Grad(Pu); Ω="body")
```

# Embedded surface operators

## `SurfaceGrad(P)` for scalar fields

Let

```math
p = p(x,y,z)
```

be a scalar field defined on a surface embedded in 3D.

`SurfaceGrad(P)` returns the tangential surface gradient.

### Embedded surface in 3D

| Operator         | Size | Component ordering |
| ---------------- | ----:| ------------------ |
| `SurfaceGrad(P)` | `2`  | `[p,1, p,2]`       |

where:

* `1` and `2` denote the local tangent directions
  `(t₁,t₂)` evaluated at the Gauss point.

Mathematically:

```math
\nabla_\Gamma p
=
\begin{bmatrix}
\partial p/\partial s_1 \\
\partial p/\partial s_2
\end{bmatrix}
```

---

## `SurfaceGrad(Pu)` for vector fields

For a 3D vector field defined on a surface:

| Operator          | Size | Component ordering                     |
| ----------------- | ----:| -------------------------------------- |
| `SurfaceGrad(Pu)` | `6`  | `[ux,1, ux,2, uy,1, uy,2, uz,1, uz,2]` |

Equivalent matrix form:

```math
\nabla_\Gamma u =
\begin{bmatrix}
u_{x,1} & u_{x,2} \\
u_{y,1} & u_{y,2} \\
u_{z,1} & u_{z,2}
\end{bmatrix}
```

---

## `SurfaceSymGrad(Pu)` for vector fields

`SurfaceSymGrad(Pu)` returns the membrane strain vector
in the local tangent coordinate system.

| Operator             | Size | Component ordering |
| -------------------- | ----:| ------------------ |
| `SurfaceSymGrad(Pu)` | `3`  | `[ε11, ε22, γ12]`  |

Explicitly:

```math
\operatorname{SurfaceSymGrad}(u)
=
\begin{bmatrix}
u_{1,1} \\
u_{2,2} \\
u_{1,2} + u_{2,1}
\end{bmatrix}
```

where:

* `1` and `2` are the local tangent directions.

The operator returns membrane strains only.
No bending terms are included.

---

## `SurfaceDiv(Pu)` for vector fields

| Operator         | Size | Component ordering |
| ---------------- | ----:| ------------------ |
| `SurfaceDiv(Pu)` | `1`  | `[ux,1 + uy,2]`    |

or equivalently:

```math
\nabla_\Gamma \cdot u
```

---

# Directional / axial operators

## `AxialGrad`

Directional gradient operator along a prescribed axial direction.

This operator computes derivatives projected onto a specified axis.

Mathematically:

```math
\nabla_a u = a \cdot \nabla u
```

where:

* (a) is the prescribed axial direction.

Unlike `SurfaceGrad`, the operator does not derive its directions from the local surface geometry.

Typical applications:

* beam/spar-like formulations,
* fiber-reinforced materials,
* directional constitutive laws,
* anisotropic transport,
* projected strain operators.

---

## `AxialGrad(P)` for scalar fields

| Operator       | Size | Component ordering |
| -------------- | ----:| ------------------ |
| `AxialGrad(P)` | `1`  | `[p,a]`            |

Equivalent form:

```math
\frac{\partial p}{\partial a}
```

---

## `AxialGrad(Pu)` for vector fields

| Operator        | Size | Component ordering   |
| --------------- | ----:| -------------------- |
| `AxialGrad(Pu)` | `3`  | `[ux,a, uy,a, uz,a]` |

Equivalent form:

```math
\frac{\partial u}{\partial a}
```

## `TangentialGrad(P)` for scalar fields

Tangential derivative along a 1D embedded manifold.

| Operator            | Size | Component ordering |
| ------------------- | ----:| ------------------ |
| `TangentialGrad(P)` | `1`  | `[p,s]`            |

where:

* `s` denotes the local tangent direction.

Mathematically:

```math
\nabla_t p
=
\frac{\partial p}{\partial s}
```

---

## `TangentialGrad(Pu)` for vector fields

| Operator             | Size | Component ordering   |
| -------------------- | ----:| -------------------- |
| `TangentialGrad(Pu)` | `3`  | `[ux,s, uy,s, uz,s]` |

Equivalent form:

```math
\frac{\partial u}{\partial s}
```

# Matrix assembly

Bilinear forms use direct compressed sparse column (CSC) assembly by default:

```julia
K = ∫(SymGrad(Pu) ⋅ D ⋅ SymGrad(Pu); Ω="body")
```

The structural sparsity pattern is built from the Gmsh element connectivity
before numerical integration. Element matrices are then accumulated directly
into the `nzval` arrays associated with that pattern. This avoids storing the
full element-level `I`, `J`, and `V` triplet arrays and substantially reduces
the memory required for large problems.

The legacy triplet-based assembly remains available explicitly:

```julia
K = ∫(SymGrad(Pu) ⋅ D ⋅ SymGrad(Pu);
      Ω="body",
      assembly=:ijv)
```

The `assembly` keyword affects bilinear forms only. Linear forms use their own
parallel vector-assembly path.

## Reduced integration

`gauss=:reduced` follows the mesh element order `p` automatically, using
`p` points on lines, `p×p` on quadrangles, and `p×p×p` on hexahedra
(one point for first-order elements); other shapes use `Gauss(max(1,2p-1))`.
`gauss=-2` retains the original Gauss-family rule, which can have a different
point layout and count.

For a Reissner–Mindlin shell, reduce the complete transverse shear term:

```julia
K = ∫(B_mb' ⋅ D_mb ⋅ B_mb; Γ="plates") +
    ∫(B_s' ⋅ D_s ⋅ B_s; Γ="plates", gauss=:reduced)
```

## Parallel CSC assembly

By default, assembly uses all Julia threads available to the process:

```julia
K = ∫(Grad(P) ⋅ Grad(P); threads=:auto)
```

The number of workers can also be selected explicitly:

```julia
K1 = ∫(Grad(P) ⋅ Grad(P); threads=1)
K4 = ∫(Grad(P) ⋅ Grad(P); threads=4)
```

With one worker, element contributions are written directly to the final
`nzval` array, and no reduction is required. With multiple workers, the first
worker uses the final array and every additional worker uses a private value
buffer with the same structural pattern. These buffers are reduced into the
final array after assembly, avoiding data races.

`element_chunk_size` controls the scheduling block size for direct CSC
assembly. The default `:auto` setting adapts the block size to the element and
worker counts and uses at most 4096 elements per block:

```julia
K = ∫(Grad(P) ⋅ Grad(P); element_chunk_size=2048)
```

Normally, the automatic setting should be preferred.

## Reusing CSC patterns with `cache=`

For repeated linear or nonlinear weak-form integrations, the recommended
interface is an explicitly shared `AssemblyCache` object:

```julia
c1 = AssemblyCache()

K1 = ∫(Grad(Pu) ⋅ D1 ⋅ Grad(Pu); Ω="body", cache=c1)
K2 = ∫(Grad(Pu) ⋅ D2 ⋅ Grad(Pu); Ω="body", cache=c1)
```

Creating `c1` does not access the current mesh. The first integral fills
the cache on demand; later integrals reuse compatible CSC structures. The
same object may be passed to compound and multifield forms, and to
nonlinear residual/tangent assembly. Different trial/test Problems and
physical groups get their own entries. Every numerical matrix is assembled
from zero and returned independently; no `fill!` is required. Pure load
integrals accept the keyword without storing a matrix pattern.

**Omitting `cache` is equivalent to `cache=nothing`.** Create the object once
outside the iteration, not inside each call. If the mesh or physical-group
topology changes, use `empty!(c1)` or create a new cache. Coefficient values
and current solution fields are evaluated afresh. The cache
is intended for ordinary CSC element assembly, not IJV, GLL or specialized
ContactGap structures. The previous name `NonlinearAssemblyCache()` is an
alias of `AssemblyCache()`.

For nonlinear forms on a fixed reference mesh, use
`c1 = AssemblyCache(; geometry=true)` to also retain the reference Jacobians,
transformed basis gradients and integration weights. Terms integrated on the
same mesh entities with the same quadrature share these arrays, including
across Newton iterations. Different quadrature rules get separate entries.
The option uses extra memory, proportional to the number of retained elements,
quadrature points and basis gradients. Linear forms continue to reuse CSC
patterns. Use `empty!(c1)` to release all entries, especially after remeshing
or changing physical groups. The nonlinear cache checks coordinates and
element connectivity before reusing a geometry entry.

### Manual CSC pattern reuse (`csc_matrix`)

The lower-level `csc_matrix` interface remains available when the user
needs direct control of the sparse matrix storage. Do not combine it with
`cache`.

For repeated assembly on the same mesh and domain with compatible trial and
test spaces, the structural pattern can be built once and reused:

```julia
Kpattern = build_csc_pattern(Pu, Pu; Ω="body")

fill!(Kpattern.nzval, 0.0)
K1 = ∫(SymGrad(Pu) ⋅ D1 ⋅ SymGrad(Pu);
       Ω="body",
       csc_matrix=Kpattern)

# Copy the numerical result if it must remain available after Kpattern is reused.
A1 = copy(K1.A)

fill!(Kpattern.nzval, 0.0)
K2 = ∫(SymGrad(Pu) ⋅ D2 ⋅ SymGrad(Pu);
       Ω="body",
       csc_matrix=Kpattern)
```

Assembly adds contributions to the existing `nzval` entries. Therefore,
`fill!(Kpattern.nzval, 0.0)` is required before every new independent
assembly. Do not call `dropzeros!(Kpattern)`: the explicitly stored zero
entries belong to the reusable structural pattern and are required by direct
CSC scatter.

The returned `SystemMatrix` wraps the supplied sparse matrix. Reusing and
clearing that pattern therefore also changes earlier results that still refer
to it; copy the assembled matrix first if both numerical results are needed.

A reusable pattern is valid only for the same mesh, selected physical domain,
and structurally compatible trial/test spaces. Equal matrix dimensions alone
do not guarantee compatibility.

When no pattern is supplied, it is created once within the integral, filled,
and numerical zeros are removed from the returned matrix.

## Compound operators and coefficient chains

For a compound bilinear form such as

```julia
B = A1 ⋅ Grad(Pu) + A2 ⋅ Pu
K = ∫(B' ⋅ D ⋅ B; Ω="body")
```

the expression is expanded into ordinary bilinear terms. With direct CSC
assembly, all expanded terms share:

- one structural pattern;
- the final `nzval` array;
- the worker-local value buffers;
- one dense nodal-coordinate array.

The worker-local buffers are cleared between expanded terms, while the final
array is retained so that the terms accumulate into the same matrix. The
pattern is therefore not rebuilt for every term.

Direct CSC assembly uses the same element kernel and Gauss-point coefficient
evaluation as the triplet path. It supports scalar coefficients, ordinary
matrices, matrix chains, and matrices whose entries are `Number` or
`ScalarField` values, including mixed matrices containing both types:

```julia
K = ∫(Grad(Pu) ⋅ A ⋅ B ⋅ C ⋅ Grad(Pu); Ω="body")
```

Elementwise coefficient fields must cover all elements of the chosen physical
group; missing data raise an error instead of being extended by nodal averaging.
Nodal coefficients are mapped to the integration elements. For constructing
such matrices through thickness or other scalar parameters, see
[parameter integration](parameter-integration.md).

Only the global scatter operation differs between the CSC and IJV paths.

## Element types and interpolation order

The CSC pattern builder does not assume a specific element shape or polynomial
order. It uses the connectivity and number of element nodes returned by Gmsh,
then expands every connected node pair to the components of the trial and test
fields.

Consequently, direct CSC assembly supports every Gmsh Lagrange element type
and interpolation order that is otherwise supported by the selected
LowLevelFEM operator and element kernel. CSC assembly does not add support for
an element or operator that is not implemented elsewhere in LowLevelFEM, but
it does not introduce an additional element-type restriction.

## Weak-Form DSL Operators

```@docs
Grad
Div
Curl
SymGrad
Id
TensorDiv
Adv
AxialGrad
TangentialGrad
SurfaceGrad
SurfaceDiv
SurfaceSymGrad
```

## Weak-Form Integration

```@docs
∫
∫Ω
∫Γ
AssemblyCache
build_csc_pattern
```

## Constitutive matrices

See [Constitutive models](constitutive.md).

## Multifield Solver

See [SystemMatrix, SystemVector and solveField](solution.md).

## Multi-point constraints

See [Boundary conditions and MPC](boundary-conditions.md) for `MultiPointConstraint`/`MPC`.

### Rigid rotation coupling

A rigid-rotation map describes the displacement induced at selected slave nodes
by a rotation field. For a slave node at position `x` relative to the master
point `x_m`, the small-rotation displacement is

```math
u_R(x) = \varphi(x) \times (x-x_m).
```

The sparse map `R` expresses this relationship in the discrete field spaces:

```math
u = u_0 + R\varphi.
```

Here `u` is the physical displacement, `u_0` is the displacement field before
adding the rigid-rotation contribution, and `\varphi` denotes the rotation
field. The map contributes to the kinematics of the selected slave region; it
does not turn the entire deformable structure into a rigid body.

For a two-field system with generalized displacements

```math
q = \begin{bmatrix} u \\ \varphi \end{bmatrix},
\qquad
q_0 = \begin{bmatrix} u_0 \\ \varphi \end{bmatrix},
```

the transformation is

```math
q = Tq_0, \qquad
T = \begin{bmatrix} I & R \\ 0 & I \end{bmatrix}.
```

Because the virtual work of the external forces must be preserved, both the
stiffness matrix and the load vector are transformed:

```math
\boxed{K_1 = T^\mathsf{T} K_0 T, \qquad f_1 = T^\mathsf{T} f_0.}
```

In particular, if `f_0 = [f_u; f_\varphi]`, the transformed generalized
rotation loads include the moment induced by the displacement forces:

```math
f_1 = \begin{bmatrix} f_u \\ f_\varphi + R^\mathsf{T}f_u \end{bmatrix}.
```

#### Example: remote coupling in a shell model

The following example assumes that `U` and `Φ` are displacement and rotation
fields, `K` is the assembled shell stiffness, `Kd` is an optional drilling
stabilization matrix, `fu` and `fφ` are assembled nodal loads, and `bc_u` and
`bc_φ` are the support boundary conditions. The physical groups `remote` and
`load` identify the master point and its slave boundary.

```julia
mpc_u = MultiPointConstraint(master="remote", slave="load", field=U)
mpc_φ = MultiPointConstraint(master="remote", slave="load", field=Φ)

R = rigidRotationMap(mpc_u, mpc_φ)

K0 = K + Kd
f0 = SystemVector([fu, fφ])

T = rigidRotationTransformation(K0, R)
K1 = T' * K0 * T
f1 = T' * f0

u0, φ = solveField(K1, f1;
                    support=[bc_u, bc_φ],
                    mpc=[mpc_u, mpc_φ])

u = u0 + R * φ
```

`rigidRotationTransformation` builds the square transformation for the
multifield degree-of-freedom ordering stored in `K0`, so the user need not
construct identity and zero blocks manually. The `Transformation` operations
act on the stiffness matrix, while `T' * f0` acts on the `SystemVector` and
preserves its field metadata.

For a load applied only to the `remote` master point, the rigid-rotation map
has no corresponding displacement rows and `R' * f_u` is zero. In that special
case `f1` equals `f0`. Forces applied on slave nodes generally induce a
nonzero additional generalized moment and require the load transformation.

After solution, use `u0 + R * φ` for the physical nodal displacement. For
visualization on the shell surface, it can be converted to element data:

```julia
u = nodesToElements(u0 + R * φ, onPhysicalGroup="shell")
```

The MPCs and the rigid-rotation transformation serve different purposes:
the MPCs impose master/slave constraints, while `T` incorporates the
rotation-induced displacement consistently into the assembled equations.

See the [Thin-Walled U-Channel Cantilever tutorial](../tutorials/u-channel-shell.md)
for the complete shell formulation, remote loading and stress recovery.

```@docs
rigidRotationMap
rigidRotationTransformation
collapseMPC
```

### Periodic boundary conditions

Periodic constraints are represented by `MPC` objects. The corresponding
master/slave node pairing must first be defined in the Gmsh model.

```julia
periodic = MPC(
    master="right",
    slave="left",
    field=U
)

u = solveField(K, f; support=[bc], mpc=[periodic])
```

## Quadrature annotations

```@docs
full
reduced
```

## Mass lumping

```@docs
consistentToLumped
```
