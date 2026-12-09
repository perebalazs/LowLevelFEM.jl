# Solution API

```@meta
CurrentModule = LowLevelFEM
```

## Matrices and right-hand sides

`SystemMatrix.A` exposes the sparse matrix. `SystemVector.a` and nodal field
`.a` expose RHS/solution matrices, with one column per independent RHS or mode.
For block systems, preserve the same `Problem` order in matrices and vectors.
`Symmetric(K, :U)` or `Symmetric(K, :L)` declares its authoritative triangle.
Solvers expand that triangle before coordinate, approximation or MPC projection,
so triangular storage is supported consistently across field, eigen and
transient solutions. The opposite triangle is intentionally ignored, following
Julia's `Symmetric` contract; projection roundoff follows the same convention.

```@docs
SystemMatrix
SystemVector
subSystemMatrix
```

## Linear field solution

```@docs
solveField
Global
```

The tutorial [matrix-level workflow](../explanations/matrix-level-workflow.md)
includes single-field, coupled-field and eigen examples. Direct solvers are
available in the base package; iterative solvers and preconditioners require
explicitly loaded optional packages described by `solveField`.

## Eigenproblems

`solveEigen(A,B)` solves `A*ϕ = λ*B*ϕ`; the physical interpretation of `λ`
depends on the chosen pencil. Dense `solver=:direct` has quadratic storage
cost; `dense_limit=1024^3` bytes guards an estimate of six full work arrays
before densification. Set a larger limit explicitly, or `nothing` to disable
the guard. This estimate is not a strict bound on backend peak memory.
For vibration, convert positive `λ=ω²` to Hz as
`sqrt(λ)/(2π)`. A buckling multiplier is not a frequency.

```@docs
solveEigen
solveEigenProblem
eigenValue
eigenVector
showEigenResults
getEigenValues
LowLevelFEM.mapEigenValues
```

`mapEigenValues` currently accepts `VectorField` eigenresults; it does not have
scalar/tensor overloads. For other field types, extract values with `eigenValue`
or request `output=:raw`.

Normalized eigenvectors have their largest-magnitude component real and
positive; `normalize=:none` keeps the backend phase. Repeated eigenspaces can
still have different bases. The unshifted default `which=:SR` applies to
general pencils. For a symmetric positive spectrum, explicit `shift=0.0`
usually converges faster. `shift` is a strict numerical lower bound, not a
physical rigid-mode filter: choose a positive cutoff to exclude zero-mode
roundoff. Shift-invert regularization is placed below the requested bound and
requests additional candidates when necessary, retaining modes just above it.

See [Linear Buckling and Prestressed Natural Frequencies](../tutorials/buckling-and-prestressed-modes.md)
for a complete mechanical application. Engineering mechanical eigen helpers and their existing result containers
are documented under [Linear API](linear.md).

## Interpolation-space transformations

Field storage remains in Gmsh/Lagrange coordinates even when the solver uses a
reduced or spectral basis. With spectral coefficients `q`, the solver uses
`u = T*q` and projects an assembled system to `T' * K * T` and `T' * f`.
The restriction `R` recovers the coefficients through `q = R*u` on
the approximation space, with `R*T ≈ I`. The usual solvers apply these
transformations automatically.

```@docs
reductionMatrices
reduced_bc_data
spectralTransformation
```

### [Lazy SEM quadrature](@id lazy-sem)

Set `basis=:spectral` when defining a field on a mesh of lines, complete
quadrangles, or complete hexahedra of uniform polynomial order. The default
`gauss=:auto` rule in weak-form integrals uses Gauss–Lobatto–Legendre (GLL)
quadrature with `p+1` points per axis, where `p` is the element order. The
ordinary Lagrange basis functions and geometry are evaluated at these points. `solveField` applies the spectral basis
transformation and returns a field in the ordinary global representation.

```julia
# docs-check: spectral-static-diffusion
using LowLevelFEM

line_mesh(n=4, order=3)
U = Field([Material("body")]; type=:ScalarField, dim=1,
          fieldName=:u, basis=:spectral)
K = ∫(Grad(U) ⋅ Grad(U))
f = ∫(U ⋅ 1.0; Γ="right")
support = [BoundaryCondition("left"; field=U, u=0.0)]
u = solveField(K, f; support)
@assert isapprox(probe(u, 0.37, 0.0, 0.0), 0.37; atol=1e-10)
```

For example, the same scalar diffusion problem can use a 3D hexahedral mesh
by replacing `line_mesh` with `structured_box_mesh` and setting `dim=3`.
The hexahedral basis uses the original high-order geometric map, including
on curved meshes, and matches shared GLL nodes using the Gmsh connectivity.

The automatic rule applies to linear, bilinear and nonlinear weak forms,
including `Potential`, on volumes and boundaries. It works with CSC assembly,
`AssemblyCache` and the IJV option for bilinear forms. Nodal and elementwise
coefficients with `sampling=:lagrange` are interpolated from their Gmsh-node
values. A coefficient with `sampling=:gll` is read directly at the selected
GLL point.

Use `gauss=:full` to select the usual Gauss rule with the spectral field, or
pass `gauss=:reduced`, an integer offset, or a Gmsh rule string. Compound
operators also accept `full(...)` and `reduced(...)` annotations. The GLL
rule is exact through degree `2p-1` per reference axis. For highly varying
coefficients, curved geometry or nonlinear responses, compare against a
higher-order rule when quadrature accuracy matters.

### Mixed-order spectral fields

On a complete tensor-product mesh of degree `p ≥ 2`, combine
`basis=:spectral` and `reducedOrder=true` to give a field its own
degree-`p-1` GLL interpolation basis. The following Q3/Q2 Stokes example
uses unit viscosity and a body force of eight to produce the parabolic
velocity `(4y*(1-y), 0)` and zero pressure. Changing the mesh order to two
gives Q2/Q1.

```julia
# docs-check: spectral-mixed-stokes
using LowLevelFEM

structured_rect_mesh(n=2, order=3)
mat = Material("body")
V = Field([mat]; type=:VectorField, dim=2, fieldName=:v, basis=:spectral)
P = Field([mat]; type=:ScalarField, dim=2, fieldName=:p, basis=:spectral,
          reducedOrder=true)

profile(x,y,z) = 4y*(1-y)
support = [BoundaryCondition(side; field=V, vx=profile, vy=0.0)
           for side in ("left", "right", "bottom", "top")]
push!(support, BoundaryCondition("leftbottom"; field=P, p=0.0))
A = ∫(Grad(V) ⋅ Grad(V))
B = (-1.0)*∫(P ⋅ Div(V))
K = SystemMatrix([A B'; B 0.0*∫(P ⋅ P)])
f = SystemVector([∫(V ⋅ [8.0, 0.0]), ∫(P ⋅ 0.0)])
v, p = solveField(K, f; support)

@assert isapprox(probe(v, 0.3, 0.5, 0.0), [1.0, 0.0]; atol=1e-10)
@assert abs(probe(p, 0.3, 0.5, 0.0)) < 1e-10
```

Both fields use the original degree-`p` geometry and global nodal storage.
The default weak-form integrals use the same `p+1` GLL points per axis for
both fields, including in coupled `Nonlinear` and `Potential` terms. The
lower-order basis is generally noncollocated on this quadrature, so its
transformed mass matrix can have off-diagonal entries. Elementwise material
fields also use the mesh-order GLL points. `spectralTransformation(P;
details=true).order` reports the pressure interpolation degree `p-1`.

### Spectral constraints and solvers

Use the ordinary `support`, `mpc`, and `coordSys` arguments with spectral
fields in `solveField`, `solveEigen`, `CDM`, `HHT`, and `FDM`. MPCs use the
Gmsh nodal values reconstructed by the spectral basis. Periodic pairs
follow the Gmsh high-order node map, including the orientation of a paired
edge or face. For example, `structured_rect_mesh` already pairs the left
and right edges.

```julia
# docs-check: spectral-periodic-diffusion
using LowLevelFEM

structured_rect_mesh(n=2, order=3)
P = Field([Material("body")]; type=:ScalarField, dim=2, fieldName=:p,
          basis=:spectral)
periodic = MPC(master="left", slave="right", field=P)
support = [BoundaryCondition(side; field=P, p=1.0) for side in ("bottom", "top")]
K = ∫(Grad(P) ⋅ Grad(P))
f = ∫(P ⋅ 2.0)
p = solveField(K, f; support, mpc=[periodic])
@assert isapprox(probe(p, 0.37, 0.5, 0.0), 1.25; atol=1e-10)
```

With `coordSys`, Dirichlet data and MPCs refer to local components. The
spectral interpolation acts on those components, then the nodal coordinate
map rotates them to global directions. Use `Global(f)` for loads given in
global components. Dirichlet traces use the field's interpolation order.
Prescribing a value at an individual Gmsh node also works when the node lies
between GLL points. Eigenmodes satisfy the homogeneous versions of the
prescribed conditions.

Remote reference nodes keep their original nodal coordinates. For a rigid
rotation, apply the existing `rigidRotationTransformation` to the static
matrix and load, or to all operators and loads in a dynamic problem.
Recover the physical displacement with `u + R*φ`, using the map from
`rigidRotationMap`. See [the remote translation and rotation example](transient.md).

Matching periodic traces can retain a diagonal spectral mass under GLL
quadrature. The transient preparation recognizes diagonal mass up to
roundoff. A reduced field, a general constraint, a varying local frame
or an explicit Gauss rule can give a coupled mass matrix.

### [Traveling wave on a periodic rod](@id spectral-periodic-wave)

For a unit-length rod of unit cross-section, the axial displacement satisfies
`ρ*uₜₜ = E*uₓₓ`. A sinusoid travels with speed `c = sqrt(E/ρ)` when the
initial velocity is the time derivative of the traveling profile. Tying the
two ends allows the wave to pass through the periodic boundary.

```julia
# docs-check: spectral-traveling-wave
using LowLevelFEM

line_mesh(n=8, order=4)
U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis=:spectral)
E, ρ = 4.0, 1.0
c = sqrt(E/ρ)
K = ∫(Grad(U) ⋅ E ⋅ Grad(U))
M = ∫(U ⋅ ρ ⋅ U)
u0 = scalarField(U, "body", (x,y,z)->sinpi(2x))
v0 = scalarField(U, "body", (x,y,z)->-2π*c*cospi(2x))
f = scalarField(U, "body", 0.0)
mpc = [MPC(master="left", slave="right", field=U)]
n, Δt = 251, 0.0005
u, v = CDM(K, M, f, u0, v0, n, Δt; mpc, velocityScheme=:central)

t = u.t[end]
@assert isapprox(probe(u, 0.37, 0.0, 0.0; step=n), sinpi(2*(0.37-c*t)); atol=5e-5)
```

For an undamped CDM run, use `Δt*ωmax < 2` for the constrained mesh. Mesh
refinement controls the spatial dispersion, while reducing the time step on
a fixed mesh controls the temporal dispersion. See the [time-step guide](@ref transient-timestep).

### GLL material fields

Elementwise `ScalarField`, `VectorField` and `TensorField` constructors on a
spectral `Problem` sample their input directly at the GLL points. `∇`, `∂x`,
`∂y` and `∂z` return GLL samples when applied to a nodal spectral solution.
The ordinary field operators, component constructors and `mapScalarField`
operate on these values and preserve their sampling layout. Nodal solution
storage follows the global Gmsh ordering.

This unit bar uses a uniaxial return map with linear isotropic hardening.
The tip traction is raised above yield, reduced for elastic unloading, then
increased past the hardened yield stress. Each equilibrium iteration uses
the last converged plastic strain and hardening. All constitutive operations
and assembly use the same GLL samples. The stress tolerance in the return map
chooses the elastic tangent consistently when the trial stress is on the
yield surface to roundoff. `copy(field)` also copies the element value blocks
when trial updates use component assignment.

```julia
# docs-check: spectral-plastic-bar
using LowLevelFEM
using LinearAlgebra

line_mesh(n=2, order=3)
U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u, basis=:spectral)
E, H, σy = 100.0, 20.0, 5.0
initial = (plastic=ScalarField(U, "body", 0.0),
           hardening=ScalarField(U, "body", 0.0))

function trial(u, previous)
    ε = ∂x(u)
    σtrial = E*(ε - previous.plastic)
    overstress = abs(σtrial) - σy - H*previous.hardening
    Δγ = mapScalarField(x -> x > 1e-12 ? x/(E+H) : 0.0, overstress)
    plastic = previous.plastic + Δγ*mapScalarField(sign, σtrial)
    hardening = previous.hardening + Δγ
    σ = E*(ε - plastic)
    Ct = mapScalarField(dγ -> dγ > 0 ? E*H/(E+H) : E, Δγ)
    return (; plastic, hardening, σ, Ct)
end

G = Grad(U)
support = [BoundaryCondition("left"; field=U, u=0.0)]

function equilibrate(u, previous, traction)
    f = ∫(U ⋅ traction; Γ="right")
    for _ in 1:8
        current = trial(u, previous)
        r = f - ∫(G ⋅ current.σ)
        K = ∫(G ⋅ current.Ct ⋅ G)
        Δu = solveField(K, r; support)
        norm(Δu.a, Inf) < 1e-12 && return u, current
        u += Δu
    end
    error("The load step failed to converge.")
end

u0 = scalarField(U, "body", 0.0)
u1, loaded = equilibrate(u0, initial, 8.0)
u2, unloaded = equilibrate(u1, loaded, 6.0)
u3, reloaded = equilibrate(u2, unloaded, 10.0)
tip = [probe(u, "right") for u in (u1, u2, u3)]
@assert isapprox(tip, [0.23, 0.21, 0.35]; atol=1e-10)
@assert isapprox(probe(unloaded.hardening, 0.37, 0.0, 0.0), 0.15; atol=1e-10)
@assert isapprox(probe(reloaded.hardening, 0.37, 0.0, 0.0), 0.25; atol=1e-10)
```

A GLL coefficient requires the matching GLL integration rule. For explicit
resampling use `nodesToElements(field; sampling=:lagrange)` or `sampling=:gll`.
Two elementwise inputs to a pointwise operation must use the same sampling.
`elementsToElements` preserves the GLL layout, including traces onto
conforming faces and edges of the same order. Gmsh element views and
`elementsToNodes` evaluate the local interpolant at the original Gmsh nodes.
`saveField` and `loadField` preserve the sample values and their layout.

## Transient integration

The [Time Integration guide](transient.md) contains the full HHT/CDM/FDM
workflow, keyword tables, support histories, solver choices and time-step
selection. The function references are [`HHT`](@ref), [`CDM`](@ref) and
[`FDM`](@ref).

| Method | System | Main choice |
|:--|:--|:--|
| HHT | Second order | Implicit dynamics and algorithmic damping. |
| CDM | Second order | Explicit displacement updates and a stability-limited step. |
| FDM | First order | Theta integration for diffusion/heat and other first-order systems. |

All three share coordinate, approximation and MPC preparation. Initial fields
have one column; `support` supplies each prescribed history once. Results are
global nodal fields at `t0+(j-1)*Δt`, including the initial sample.

## Operator modifications and nonlinear iteration

See [Operator updates and nonlinear iteration](@ref transient-callbacks) for
`modifyA2`, `modifyA1`, `modifyA0`, `modifyRHS`, callback state members and
nonlinear tolerances. Each callback defaults to `nothing`. HHT/FDM iterate
within a step; CDM keeps explicit displacement updates.

## First-order accuracy analysis

```@docs
FDMaccuracyAnalysis
```

## Transient preparation helpers

These lower-level helpers implement the shared preparation/reconstruction;
ordinary applications call HHT, CDM or FDM directly.

```@docs
LowLevelFEM.prepare_transient_system
LowLevelFEM.reconstruct_transient_solution
```

## Iterative convergence

An unconverged CG or GMRES solve raises `LinearSolveConvergenceError` by default.
The exception exposes `solver`, `iterations`, and the true `residual_norm`.
This also stops HHT and FDM when an inner linear solve fails.

Use `solveroptions=(reltol=1e-8, maxiter=5000, on_failure=:warn)` only when
you explicitly want a warning and the last iterate instead.

```@docs
LinearSolveConvergenceError
```
