# Nonlinear Formulations with the DSL

A nonlinear model needs kinematics, a constitutive response, an assembled
residual/tangent, and an equilibrium iteration. Use `solveField(K, R; support)`
for a single linear correction. For a complete Newton solve, pass an energy
functional or an assembly callback with `nonlinear=true`. See the
[nonlinear solver options](@ref mixed-energy-newton).
The old dedicated total-Lagrangian assembly functions remain in the
[legacy nonlinear reference](../reference/nonlinear.md).

## Automatic differentiation of a nonlinear weak form

For a single nodal unknown, `Nonlinear` can assemble the residual and its
consistent Jacobian of the **discretized** weak form in the same quadrature
loop. It uses the optional ForwardDiff extension (`using ForwardDiff`).
Existing linear assembly and matrix-based solves do not require ForwardDiff.

For example, consider temperature-dependent diffusion with
`q(t,g) = (1 + t^2) * g`. The finite-element form can be written almost
exactly as the mathematical expression:

```julia
using LowLevelFEM, ForwardDiff, LinearAlgebra

let
    structured_rect_mesh(n=4, order=1)
    T = Field([Material("body")]; type=:ScalarField, dim=2, fieldName=:t)
    t = scalarField(T, "body", 0.0)

    q = Nonlinear((s, g) -> (1 + s^2) * g)
    f = ∫(T ⋅ 0.5; Γ="right")
    support = [BoundaryCondition("left"; field=T, t=0.0)]
    free = freeDoFs(T, support)

    for i in 1:30
        r, K = ∫(Grad(T)' ⋅ q(T(t), Grad(T)(t)); Ω="body")
        R = f - r
        norm(R.a[free]) < 1e-10 && break
        t = t + solveField(K, R; support)
    end
    r, K = ∫(Grad(T)' ⋅ q(T(t), Grad(T)(t)); Ω="body")
    @assert norm((f-r).a[free]) < 1e-10
end
```

Using `T(t)` or `Grad(T)(t)` constructs deferred pointwise operator
arguments; it does not interpolate a new field in advance. The user
function receives the actual values at each quadrature point. Both the
residual and its derivative use those same values. One-component operator
outputs are scalars; multi-component outputs are vectors in the existing DSL
component order.

The same interface works for a vector or tensor unknown, including composed
operators (e.g. `B = A₁ ⋅ Grad(U) + A₂ ⋅ U`):

```julia
B = SymGrad(U)
σ = Nonlinear(ε -> D₀ * ε + α * dot(ε, ε) * ε)
r, K = ∫(B' ⋅ σ(B(u)); Ω="body")
```

Known Number and ScalarField coefficients in operator chains keep their
usual meaning. To use a spatially varying constitutive matrix directly
inside a response, pass it as an explicit fixed argument, e.g.
`σ = Nonlinear((ε,D) -> D*ε)` and `σ(B(u), Dfield)`. Those coefficients
are sampled in the usual way and held fixed during differentiation;
dependencies on the unknown must be expressed through operator arguments.
Functions should use generic Julia arithmetic and must not mutate
Gauss-point history during evaluation.

## Coupled nonlinear fields and sums

Different fields on the same reference mesh can be supplied to a response.
Each bound operator argument acts on one Problem; combine different fields
as separate arguments in the response. Compound tests can span fields.
For a mixed displacement–pressure formulation, let `U` and `Q` be the
displacement and pressure descriptors and `u` and `p` their current nodal
solutions. Define the first Piola stress `P` and the volume constraint `c`
as pointwise `Nonlinear` functions. For a finite bulk modulus `κ`:

```julia
G = Grad(U)
c1 = AssemblyCache()

r, K = ∫(G' ⋅ P(G(u), Q(p)) +
         Q ⋅ c(G(u)) -
         Q ⋅ (1/κ) ⋅ Q; Ω="body", cache=c1)
```

The result contains the complete block tangent, including the off-diagonal
derivatives, and a `SystemVector` residual. Field order is the first
occurrence of each test field, followed by any trial-only fields. A bilinear
term contributes its action on the current solution to the residual and its
matrix to the tangent. A known linear load contributes only to the residual,
with its supplied sign. If a linear trial field has no nonlinear argument
elsewhere in the sum, specify its current solution with `at=(u,p,...)`.

A Newton correction uses the existing mixed solver:

```julia
R = f - r
Δu, Δp = solveField(K, R; support)
u = u + Δu
p = p + Δp
```

For reduced-order fields, MPCs or other constraints, assess convergence in
the admissible test space, not in the unprojected nodal residual. For
homogeneous corrections, `LowLevelFEM.prepare_multifield_system(K, R,
support).B` is the projected free residual in the solver's coordinates.

The optional `AssemblyCache` reuses structural CSC patterns and the reference
geometry used by nonlinear terms. Use `AssemblyCache(; geometry=false)` to
retain only CSC patterns. Pass `cache=c1` explicitly to reuse the same
object; omitting the keyword means `cache=nothing`. The previous
`NonlinearAssemblyCache()` name is an alias. Every residual and tangent is
recomputed from the current material values and solution. Returned matrices
remain independent. Physical-group membership changes refresh the affected
CSC patterns. Clear the cache with `empty!(c1)` after remeshing within the same
entities. Each worker also reuses its local
operator matrices, product buffers and ForwardDiff configuration during
assembly.

The nonlinear DSL supports single-step nodal states, `Ω`/`Γ`, scalar
weights, a common Gauss rule per nonlinear term and threaded CSC assembly.
Spectral fields default to GLL quadrature. Nonlinear ContactGap linearization
and stored Gauss-point history remain outside this DSL. In a manual Newton
loop, set prescribed values in the current solution and use homogeneous
correction conditions. The built-in solver handles this projection automatically.

## Assemble from a scalar potential

For a variational formulation, pass the whole scalar density to
[`Potential`](@ref). For example, a mixed Neo-Hookean density per reference
volume can use the displacement gradient and pressure as its arguments.

```julia
using ForwardDiff, LinearAlgebra

function ψ(g, p)
    F = I + transpose(reshape(g, 3, 3))
    J = det(F)
    return μ/2 * (sum(abs2, F)/J^(2/3) - 3) + p*log(J) - p^2/(2κ)
end

G = Grad(U)
energy = Potential(ψ)
r, K = ∫(energy(G(u), Q(p)); Ω="body", cache=c1)
```

Here `μ` and `κ` are the shear and bulk moduli. The gradient of the density
provides the stress and pressure residual terms. Its Hessian supplies all
four tangent blocks. LowLevelFEM obtains the test operators from the state
arguments. External loads can be assembled separately and applied to the
residual as above. Use `Nonlinear` for explicitly prescribed response laws,
including the linearization of a follower load.

Pass bare operators to defer evaluation until the current fields are known.
For a conservative external work functional `W` and initial fields `u0, p0`,
the same density can drive an adaptive mixed solve.

```julia
Ψ = ∫(energy(G, Q); Ω="body", cache=c1)
u, p = solveField(Ψ; initial=(u0,p0), support, work=W, nonlinear=true, steps=4)
E, r, K = variations(Ψ - W, u, p)
```

## Kinematics from a displacement field

For a three-component displacement field `u`, construct the deformation gradient
and right Cauchy–Green tensor:

```julia
H = u ∘ ∇
F = unitTensor(H) + H
C = F' * F
```

This is field calculus on computed values. A 2D displacement needs a deliberate
3D embedding and an appropriate plane-strain or plane-stress constitutive
assumption; expansion alone does not solve a plane-stress reduction.

## Energy-based response

Load `Tensors` and define a differentiable `ψ(C,p)` using its tensor operations.
Then evaluate stress and material tangent at element nodes:

```julia
response = energyMaterial(ψ, C; params=(μ=mat.μ, λ=mat.λ))
S = response.S
D_dsl = response.D
```

The tangent already uses the DSL order `[xx,yy,zz,xy,yz,zx]`. Use `IIPiolaKirchhoff` or `tangentMatrix` when only one response is needed.
Constitutive sampling and Gauss-point interpolation are distinct operations;
convert coefficient representations where required by the chosen assembly path.
See [Constitutive API](../reference/constitutive.md) for conventions and restrictions.

## Equilibrium and tangent consistency

At each load step, evaluate the residual and a consistent tangent for the chosen
reference/current configuration. Material and geometric terms, follower loads,
constraints and any contact active-set updates must all match that formulation.
The built-in solver checks convergence of the free residual at each load
step. Keep a manual loop when you need an additional increment criterion
or explicit updates of internal material variables.

For a concrete DSL geometric-stiffness application, see
[Linear Buckling and Prestressed Natural Frequencies](buckling-and-prestressed-modes.md).
That tutorial linearizes around a preloaded state; it does not replace a
finite-deformation equilibrium solve.

For a complete nonlinear transient calculation, see
[Nonlinear Cantilever Dynamics: Secant vs Newton-Type HHT](cantilever-hht-secant-vs-newton.md).
It compares the same internal-force residual with secant and analytical tangent
updates, including the limitation of the interpolated-stress tangent.

## Check anisotropic shear ordering independently

This optional material-response example checks the shared tangent ordering
against three distinct engineering shear moduli. It is a
constitutive check, not a nonlinear equilibrium simulation. `Tensors` must
already be installed and is loaded explicitly.

```julia
# docs-check: energy-material; optional
using LowLevelFEM, Tensors

gmsh.initialize()
try
    structured_box_mesh(n=1, order=1)
    P = Field([Material("body")], type=:TensorField, dim=3)
    C = TensorField(P, "body", [1.0 0.2 0.3; 0.2 1.0 0.4; 0.3 0.4 1.0])
    psi(C,p) = p.a/8*(C[1,2]+C[2,1])^2 +
               p.b/8*(C[2,3]+C[3,2])^2 + p.c/8*(C[3,1]+C[1,3])^2
    response = energyMaterial(psi, C; params=(a=2.0,b=3.0,c=5.0))
    D_dsl = response.D
    for (i,mu) in zip(4:6,(2.0,3.0,5.0))
        @assert all(A -> maximum(abs.(A .- mu)) < 1e-10, D_dsl[i,i].A)
    end
    @assert all(A -> maximum(abs.(A .- 0.4)) < 1e-10, response.S[1,2].A)
finally
    gmsh.finalize()
end
```
