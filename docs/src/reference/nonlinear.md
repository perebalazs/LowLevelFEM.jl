# Nonlinear Assembly API

```@meta
CurrentModule = LowLevelFEM
```

Dedicated total-Lagrangian assembly, stress and follower-load routines retained
for compatibility. Modern [constitutive response and tensor conversion](constitutive.md)
and [DSL nonlinear formulations](../tutorials/nonlinear-large-deformation.md)
are documented separately.

## Automatic differentiation of weak forms

```@docs
Nonlinear
Potential
Gradient
Derivative
```

See the [nonlinear DSL tutorial](../tutorials/nonlinear-large-deformation.md)
for a complete Newton iteration using the existing linear solver. The shared
[`AssemblyCache`](@ref) supports both
linear and nonlinear forms; `NonlinearAssemblyCache()` remains an alias.

`Potential(ψ)` takes a scalar density and assembles its first and second
variations together. See the [mixed potential example](../tutorials/nonlinear-large-deformation.md#assemble-from-a-scalar-potential).

The scalar energy determines the constitutive derivatives. For a
deformation-gradient matrix `F` and pressure `p`, write

```julia
P = Gradient(H -> ψ(H, p), F)      # ∂ψ/∂F
c = Derivative(q -> ψ(F, q), p)    # ∂ψ/∂p
```

For `ψ(F)`, the stress expression is `Gradient(ψ, F)`. These operations
use ForwardDiff and support its nested differentiation in nonlinear
assembly. `Gradient` preserves the input array shape. `Grad(U)` creates
the spatial weak-form operator for the field descriptor `U`.

## Choosing an assembly mode

Start with `Nonlinear(σ)` for a stress response or `Potential(ψ)` for an
energy density. Both accept the same optional `mode` keyword.

```julia
σ(ε) = C * ε
Nonlinear(σ)                     # Automatic choice
Nonlinear(σ; mode=:interactive)  # Edit the formula and rerun a notebook
Nonlinear(σ; mode=:production)   # Assemble the same law many times

ψ(ε) = ε' * C * ε / 2
Potential(ψ)                     # Automatic choice
Potential(ψ; mode=:interactive)  # Edit the formula and rerun a notebook
Potential(ψ; mode=:production)   # Assemble the same law many times
```

The default `mode=:auto` shares compiled assembly code across formulas for
direct evaluations, linear solves and single-step Newton solves. With
`solveField(...; nonlinear=true, steps=...)` and more than one requested
load step, Julia specializes assembly for each response or density. This
also applies to integrals evaluated directly inside a Newton callback.
Adaptive retries do not switch modes.

Use `:interactive` to keep the shared code even during load stepping.
In a hand-written Newton loop, `:auto` treats each integral as a direct
evaluation. Choose `:production` if faster repeated calls outweigh the
longer first compilation. An explicit mode applies only to that response
or density. All modes use the same quadrature and derivatives.

## Pointwise coefficients and allocations

Pass spatially varying coefficients to the density so that nonlinear
operations act on their interpolated values. For example, on a 2D
meridional mesh with radial coordinate `x` and axial coordinate `y`:

```julia
using LinearAlgebra
R = ScalarField(U, "body", (x,y,z) -> x)
ψ = let C = ConstitutiveMatrix(:Axisymmetric, mat)
    (g, u, r) -> begin
        ε = [g[1], g[4], u[1]/r, g[2]+g[3]]
        π*r*dot(ε, C, ε)
    end
end
Π = ∫(Potential(ψ; mode=:production)(Grad(U), U, R); Ω="body")
```

Here `u[1]/r` is evaluated at the quadrature point. Passing `1/R` as a
coefficient would interpolate nodal reciprocals, which are undefined on
the axis. For a mesh touching the axis, constrain the radial displacement
there and use interior Gauss points. If a quadrature point lies on the
axis, the density must also handle the regular limit of the quotient.

The `let` block captures the material matrix locally. The three-argument
`dot` avoids a temporary matrix-vector product. Operator input vectors are
reused within each worker. Use `copy` to keep values beyond the current call.

## Single-field energy functionals

Bare operators defer integration until a nodal field is supplied. For a bar
with axial rigidity `EA` and an end force `F`, the total potential is the
stored strain energy minus the work of the force.

```julia
using LowLevelFEM, ForwardDiff

line_mesh(n=2)
U = Field([Material("body")]; type=:ScalarField, dim=1, fieldName=:u)
G = Grad(U)
EA, F = 100.0, 5.0
ψ = Potential(g -> EA*g^2/2)
φ = Potential(s -> -F*s)
Π = ∫(ψ(G); Ω="body") + ∫(φ(U); Γ="right")
support = [BoundaryCondition("left"; field=U, u=0.0)]
u = solveField(Π; support)
energy, r, K = variations(Π, u)
gmsh.finalize()
```

By default, `solveField(Π; support)` assumes that the total potential is at
most quadratic in the unknowns. Its second variation is then constant, so
one linear solve suffices. **Set `nonlinear=true` if the tangent depends on
the unknowns.** The solver does not detect nonlinearity. Omitting the flag
in that case gives only the linearization at zero, which can be singular.
The older `linear=true` and `quadratic=true` annotations remain optional.
With local axes the energy still uses global components, and prescribed
components and MPCs use the solver's local axes.

Use `Π(u)`, `δ(Π)(u)` or `δ2(Π)(u)` for a single quantity and
`δ_δ2(Π)(u)` for the pair. The equivalent forms `δ²(Π)` and `δ(δ(Π))`
denote the second variation. To use selective integration, add integrals
with distinct `gauss` settings. Each setting applies to the energy and
both variations, including the default GLL rule with `basis=:spectral`.

```@docs
EnergyFunctional
δ
δ2
δ_δ2
variations
```

## [Mixed energies and nonlinear solution](@id mixed-energy-newton)

The arguments of a density can refer to several fields on the same mesh.
Supply one nodal state for each distinct field in its order of first
appearance across the integrals. Repeating `U` in a density, for example
`ψ(U, Grad(U), Q)`, still uses only one displacement state. An integral
involving just one field contributes to that field's blocks. The residual
and tangent are a `SystemVector` and a block `SystemMatrix` in the same order.

The following example assumes a vector field `U`, a reduced scalar field
`Q`, an energy density `ψ(g,p)` wrapped in `Potential`, a prescribed traction
`t` along the first axis and a list of essential conditions `support`.
A full plane-strain example is in `examples/energy-functional-mixed.ipynb`.

```julia
cache = AssemblyCache()
Ψ = ∫(ψ(Grad(U), Q); Ω="body", cache)
W = ∫(Potential(v -> t*v[1])(U); Γ="right", cache)
Π = Ψ - W
energy, r, K = variations(Π, u0, p0)
u, p = solveField(Π; nonlinear=true, support, initial=(u0,p0))
```

For proportional load stepping give the **external work** separately.
At each factor `λ` the solver uses `Ψ - λ*W`. Subtracting `W` in the first
argument as well would count the load twice. A function of `λ` can describe
a more general path. Either approach leaves constant Dirichlet values
unchanged. To prescribe a displacement path, pass a function such as
`support = λ -> [BoundaryCondition("left"; field=U, ux=λ*d)]`.

```julia
result = solveField(Ψ; nonlinear=true, support, initial=(u0,p0),
                    work=W, steps=4, return_info=true)
u, p = result.solution
result.history[end].residuals

u, p = solveField(λ -> Ψ - λ^2*W; nonlinear=true, support,
                  initial=(u0,p0), steps=4)
```

With fixed data and a single complete potential there is no load path to
subdivide. A failed Newton solve raises an error. For a load path, `steps`
sets the initial increment to `1/steps`. Use `adaptive=false` for exactly
equal increments. A failed attempt can be retried at half its increment with
adaptation enabled. Only converged states advance the load factor and commit the supplied
material history.

### Animating the load path in Gmsh

By default, the solver returns only the final fields. To animate 20 equal
load increments, use the same mixed problem with fixed step size.

```julia
u, p = solveField(Ψ; support, nonlinear=true, work=W,
                  steps=20, adaptive=false, save_every=1)
showDoFResults(u, :uvec; visible=true, factor=1.0)
showDoFResults(p, :p)
openPostProcessor()
```

In Gmsh, press Play to animate the displacement. Select the pressure view
to see the corresponding pressure field. Column `j` of `u.a` and `p.a`
corresponds to load factor `u.t[j] == p.t[j]`, rather than physical time.
Use `u.a[:, end]` and `p.a[:, end]` for the final nodal values.

With `save_every=k`, the solver saves every k-th converged step and always
includes the final step exactly once. The initial guess is not an equilibrium
solution in general and is excluded. With the default `adaptive=true`, the
number of frames may differ from `steps`. Rejected attempts appear only in
`result.history` when `return_info=true`. The saved fields are then in
`result.solution`. The solver returns only the final material state.

### Direct weak forms

A callback can also return `(r,K)` in global nodal coordinates. For example,
combine a mixed internal energy with a deformation-dependent follower load
whose linearization is available in the nonlinear weak-form DSL. Here
`load` is a `Nonlinear` traction law. Supplying `at=(u,p)` retains the zero
pressure blocks of the load. The sign of the load tangent must match the
sign of the load in the residual.

```julia
function assemble(λ, u, p)
    r, K = δ_δ2(Ψ)(u,p)
    f, H = ∫(U ⋅ load(Grad(U)(u)); Γ="right", at=(u,p), cache)
    return r - λ*f, K - λ*H
end
u, p = solveField(assemble; nonlinear=true, initial=(u0,p0), support, steps=4)
```

### Field-wise convergence and line search

With the default `scaling=:none`, Newton's method tests the Euclidean norm
of the projected free residual. Constraint reactions are excluded.
Use `scaling=:auto` when different fields have different units or magnitudes.
For instance, take a mixed displacement–pressure functional with fields
ordered as `(u,p)`.

```julia
result = solveField(Ψ; nonlinear=true, support, initial=(u0,p0), work=W,
                    steps=4, scaling=:auto, rtol=1e-8, atol=(1e-8,1e-11),
                    return_info=true)
last_step = result.history[end]
last_step.block_residuals
last_step.block_tolerances
```

Each attempted load step starts with the free residual of each block after
rotation, approximation, MPC projection and prescribed values. For block
$i$ let $R_i$ denote its norm. The solver freezes the thresholds $T_i$
for the entire attempt and checks

```math
T_i = \max\left(a_i,\, b_i\max(R_i^{(0)},s_i)\right),\qquad
\eta = \max_i R_i/T_i \leq 1.
```

Here $a_i$ and $b_i$ are the absolute and relative tolerances. Either
keyword accepts one number or a tuple in field order. The reference floors
$s_i$ are zero in automatic mode. To keep a meaningful reference when an
equation starts at equilibrium, set positive floors such as
`scaling=(1e3,1e-4)` in the respective physical units or choose positive
absolute tolerances. At zero threshold only a zero residual passes.

The line search uses the same $\eta$ as the stopping test. The history
reports this dimensionless ratio as `residual` in scaled mode. The block
norms and thresholds retain their own units. Scaling leaves the tangent,
right-hand side and linear solve unchanged.

### Material history

Supply the last converged internal variables as `state` to an assembly
callback. The extra argument follows all solution fields. Return
`(r, K, trial_state)` from the callback. A typical one-field solve is

```julia
u, state = solveField(assemble; nonlinear=true, support, initial=u0, state=state0)
```

For multiple solution fields use `(u,p), state = solveField(...)`. With
`return_info=true` read `result.solution` and `result.state` separately.
The callback must compute each trial from the last **converged load step**.
Newton iterates, line-search trials and failed load attempts cannot advance
the committed variables. A successful cutback commits its intermediate
state before continuing toward the original target.

By default, the solver gives the callback an isolated copy on every
evaluation. Fields retain their mesh descriptors. For custom containers
supply `state_copy=my_copy` when necessary. Use `state_copy=identity` only
when the input is read-only and the update returns fresh data. The solver
cannot undo writes to global arrays, external objects or shared model data.
See [J2 plasticity with spectral elements](../tutorials/cantilever-sem-plasticity.md)
for a complete load–unload cycle.

See [`solveField`](@ref) for tolerances, solver options and the attempt log.

```@docs
NonlinearConvergenceError
```

## Legacy Kinematics and Constitutive Terms

```@docs
nodePositionVector
materialTangentMatrix
initialStressMatrix
IIPiolaKirchhoffStress
```

## Nonlinear Assembly

```@docs
externalTangentFollower
internalForceVector
```

## Visualization

```@docs
showDeformationResults
```

## Legacy derivative helpers

```@docs
∇_old
grad_xy
```
