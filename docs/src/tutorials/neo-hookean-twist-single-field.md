# Finite-Deformation Torsion with a Displacement Field

A clamped Neo-Hookean bar twists under a follower traction. The example
uses the nonlinear weak-form DSL to assemble both the internal response and
the configuration-dependent load, then solves equilibrium by Newton
iteration with adaptive load increments.

## Notebook

[neo-hookean-twist-single-field.ipynb](https://github.com/perebalazs/LowLevelFEM.jl/blob/main/examples/neo-hookean-twist-single-field.ipynb)

The 10 × 1 × 1 bar uses a 20 × 2 × 2 hexahedral mesh with quadratic
Lagrange displacement interpolation and the default Gauss quadrature. The
material has `E = 200` and `ν = 0.49` in consistent units. Load
ForwardDiff.jl to enable automatic differentiation.

## Energy and internal weak form

Use the deformation gradient $\mathbf F=\mathbf I+\nabla_X\mathbf u$
and $J=\det\mathbf F>0$. The volumetric penalty in the free-energy
density limits volume changes.

```math
\psi(\mathbf F)=
\frac{\mu}{2}\left(J^{-2/3}\mathbf F:\mathbf F-3\right)
+\frac{\kappa}{2}(\log J)^2.
```

The first Piola stress is the derivative of $\psi$ with respect to
$\mathbf F$. In the code, `deformation_gradient` reconstructs the
matrix from the component order of `Grad(U)`. Differentiating the energy
with respect to that input gives the stress components in the order used
by the test operator.

```julia
piola = Nonlinear(g -> Gradient(ψ ∘ deformation_gradient, g))
r, K_int = ∫(G' ⋅ piola(G(u_trial)); Ω="body", cache=volume_cache)
```

## Follower traction and Newton iteration

On the right face, the reference traction is
$\mathbf t_0=30[0,-(Z-0.5),Y-0.5]^{\mathsf T}$ in the reference
coordinates $Y,Z$. The applied traction per unit reference area is
$\lambda\mathbf F\mathbf t_0$, where $\lambda$ increases from zero
to one. The reference traction is tangential to the face, so only
tangential derivatives enter this product.

```julia
f, K_ext = ∫(U ⋅ traction(G(u_trial), ty, tz);
             Γ="right", cache=surface_cache)
R = λ_trial * f - r
K = K_int - λ_trial * K_ext
```

The follower-load tangent contributes with a minus sign, and the complete
tangent is generally nonsymmetric. The relative residual is evaluated on
the free displacement degrees of freedom. If Newton fails or a trial state
has a nonpositive $J$ at a quadrature point, reduce the load increment and
retry from the last accepted state.

The saved run reaches the full load in 53 accepted steps with one
rejected attempt. The log shows the Newton corrections for each trial.
The Gmsh displacement view follows the accepted load factors.

## Related

- [Finite-deformation torsion with a displacement–pressure potential](neo-hookean-twist-mixed-p-potential.md)
- [Nonlinear formulations with the DSL](nonlinear-large-deformation.md)
