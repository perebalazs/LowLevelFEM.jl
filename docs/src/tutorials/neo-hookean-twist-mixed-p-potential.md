# Finite-Deformation Torsion with a Displacement–Pressure Potential

This example uses the same clamped bar, follower traction and Gauss
quadrature as the [displacement formulation](neo-hookean-twist-single-field.md).
An independent pressure field describes the volumetric response of the
nearly incompressible material.

## Notebook

[neo-hookean-twist-mixed-p-potential.ipynb](https://github.com/perebalazs/LowLevelFEM.jl/blob/main/examples/neo-hookean-twist-mixed-p-potential.ipynb)

Use quadratic Lagrange displacement and continuous linear Lagrange pressure
on the same hexahedra (Q2/Q1). In LowLevelFEM, `reducedOrder=true` on
the pressure descriptor selects the lower-order approximation on the
quadratic mesh. Only displacement is prescribed at the clamp.

## Mixed potential

The scalar density couples the deformation gradient $\mathbf F$ and
pressure $p$. With $J=\det\mathbf F$, the volumetric part is
$p\log J-p^2/(2\kappa)$.

```math
\psi(\mathbf F,p)=
\frac{\mu}{2}\left(J^{-2/3}\mathbf F:\mathbf F-3\right)
+p\log J-\frac{p^2}{2\kappa}.
```

The pressure residual is associated with $\log J-p/\kappa=0$ and is
enforced in the pressure test space. Pointwise elimination of $p$
recovers the displacement formulation's volumetric penalty. Here $p$
is a tensile-positive volumetric Kirchhoff stress, with the corresponding
Cauchy contribution $p/J$.

```julia
energy = Potential((g, p) -> ψ(deformation_gradient(g), p))
r, K_int = ∫(energy(G(u_trial), Q(p_trial)); Ω="body", cache=volume_cache)
f, K_ext = ∫(U ⋅ traction(G(u_trial), ty, tz);
             Γ="right", at=(u_trial, p_trial), cache=surface_cache)
```

Load ForwardDiff.jl to enable `Potential`. Its first variation gives the
internal displacement and pressure residuals, and its second variation gives
all four tangent blocks. The `at=(u_trial, p_trial)` argument gives the
surface form the same field order as the volume form.

## Coupled corrections and results

Solve the displacement and pressure corrections together using
$\mathbf K_{\mathrm{int}}-\lambda\mathbf K_{\mathrm{ext}}$.
Use the residual projected onto the free solver space to test convergence.
The projection accounts for the lower-order pressure space.

The saved runs use the same adaptive step controls. The counts below include
the Newton corrections in accepted steps.

| Formulation | Accepted steps | Rejected attempts | Newton corrections |
|:--|--:|--:|--:|
| Displacement (Q2) | 53 | 1 | 382 |
| Displacement–pressure (Q2/Q1) | 53 | 0 | 209 |

Use the two Gmsh views to inspect the displacement and volumetric
Kirchhoff stress at each accepted load factor.

## Related

- [Finite-deformation torsion with a displacement field](neo-hookean-twist-single-field.md)
- [Scalar potentials in the nonlinear DSL](nonlinear-large-deformation.md#Assemble-from-a-scalar-potential)
