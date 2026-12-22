# Cantilever Loading and Unloading with J2 Plasticity

This example follows the elastic–plastic response of a rectangular cantilever
through loading and unloading. The displacement uses hexahedral spectral
elements. The material state is stored separately at each element's
Gauss–Lobatto–Legendre (GLL) points.

## Notebook

[cantilever-sem-plasticity.ipynb](https://github.com/perebalazs/LowLevelFEM.jl/blob/main/examples/cantilever-sem-plasticity.ipynb)

The beam measures 100 × 20 × 10 mm. The left face is clamped, and a uniform
downward traction on the right face increases to a total force of 1400 N,
then returns to zero. The material uses small-strain von Mises plasticity
with linear isotropic hardening. The parameters are `E = 200000` MPa,
`ν = 0.3`, initial yield stress `σy = 250` MPa and hardening modulus
`H = 20000` MPa.

## Radial return at GLL points

The symmetric displacement gradient supplies the total strain. For the
current trial displacement, use the plastic strain and equivalent plastic
strain $\alpha_n$ from the last converged load step to compute the
elastic trial stress. Let $\mathbf s$ be its deviator and
$q=\sqrt{3\mathbf s:\mathbf s/2}$ the trial equivalent stress.

```math
\Delta\gamma=\frac{\max(q-\sigma_y-H\alpha_n,0)}{3G+H},
\qquad
\Delta\boldsymbol\varepsilon^p
=\frac{3\Delta\gamma}{2\max(q,\sigma_y)}\mathbf s.
```

The return map updates the plastic strain, hardening variable and stress
using LowLevelFEM field algebra. The `TensorField` and `ScalarField` that
hold the material history are elementwise fields on the GLL points, so
adjacent elements retain independent states even at coincident points.

## Equilibrium and load history

The notebook calls the general Newton solver once per requested load level.
Each interval starts from the previous converged displacement and material
state. The load factor `t` interpolates from the previous force to the next
one, including on the unloading branch. The example uses full Newton
corrections. If an increment fails, the solver can still subdivide the
interval without changing the requested output levels.

```julia
reference = max(maximum(abs, loads), 1.0) * norm(view(f_unit.a, free, :))

function assemble(t, u, accepted)
    F = previous + t*(force - previous)
    trial = return_mapping(u, accepted)
    f_int = ∫(B ⋅ tensorToVector(trial.σ); Ω="body", gauss=:gll)
    K = ∫(B ⋅ material_tangent(trial) ⋅ B; Ω="body", gauss=:gll, cache)
    return f_int - F*f_unit, Symmetric(K), (; trial.εp, trial.α, trial.σ_vm)
end

u, state = solveField(assemble; nonlinear=true, support, initial=u,
                      state, state_copy=identity, scaling=(reference,),
                      rtol=1e-7, atol=0.0, maxiter=300, line_search=false)
```

The residual is internal minus external force. Newton solves
`K*Δu = -r` on the free subspace. The reference floor is the norm of the
peak applied force on free DOFs, so unloading to zero still has a finite
tolerance. The return map creates fresh fields and reads the accepted
history without modifying it. This permits `state_copy=identity`. Only
a converged increment updates the material history. Set
`update_stiffness=false` in the notebook to compare with the elastic tangent.

With the default quadratic mesh, the mean tip deflection is about 1.721 mm
at maximum load and 0.330 mm after unloading. The load–deflection plot uses
Plots.jl. The Gmsh views animate the displacement and von Mises stress, with
one frame per converged load level.

## Related

- [Spectral fields and GLL material history](../reference/solution.md#GLL-material-fields)
- [Field algebra and calculus](../reference/field-calculus.md)
