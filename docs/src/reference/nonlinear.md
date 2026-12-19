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
u = solveField(Π; support, linear=true)
energy, r, K = variations(Π, u)
gmsh.finalize()
```

With `quadratic=true` on **each** integral use `solveField(Π; support)`.
Either declaration asserts that the total energy is at most quadratic.
Without a declaration the linear solver rejects the request. Use
`nonlinear=true` to solve general stationary equations. With local
axes the energy still uses global components, and prescribed components
and MPCs use the solver's local axes.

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
adaptation enabled. Only converged states advance the load factor. No
history variables or other external mutations are rolled back automatically.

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

Newton's method tests the Euclidean norm of the **projected free residual**.
The full residual can contain nonzero support reactions. The line search
uses the residual norm so it also works for saddle points and nonconservative
loads. This norm does not rescale blocks with different units. Choose
consistent units and check both field equations in poorly scaled problems.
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
