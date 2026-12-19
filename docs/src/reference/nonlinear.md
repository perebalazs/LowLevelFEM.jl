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
Without a declaration the linear solver rejects the request. With local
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
