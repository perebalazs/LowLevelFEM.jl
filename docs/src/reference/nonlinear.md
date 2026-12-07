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
