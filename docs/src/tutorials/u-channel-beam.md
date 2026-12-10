# U-Channel Cantilever Loaded through the Shear Center

This example computes section properties from a two-dimensional U-channel
mesh and uses them in a three-dimensional Timoshenko beam model. The tip
force acts through the shear center.

## Example

- [U-beam_as_beam.ipynb](https://github.com/perebalazs/LowLevelFEM.jl/blob/main/examples/U-beam_as_beam.ipynb)
- [U-section.geo](https://github.com/perebalazs/LowLevelFEM.jl/blob/main/examples/U-section.geo)
- [U-beam_as_beam.geo](https://github.com/perebalazs/LowLevelFEM.jl/blob/main/examples/U-beam_as_beam.geo)

Keep both geometry files in the notebook's working directory. The section
is 50 mm wide and 100 mm high with a uniform thickness of 5 mm. The
cantilever runs along the global $z$ axis and is 500 mm long.

## Cross-section analysis

Integrate the area, centroid and second moments of the section in the
$xy$ plane. The Prandtl stress-function solution gives the Saint-Venant
torsion constant. Two section flexure problems for unit transverse forces
give the effective shear areas by matching the shear energy.

Symmetry places the shear center on $y=0$. The moment of the unit
$y$-shear stress about the centroid gives its signed offset
$e=x_S-x_C$. With centroidal coordinates $\xi=x-x_C$, $\eta=y-y_C$
and the shear components for unit $V_y$, the offset is

```math
e=\int_A\left(\xi\,\tau_{zy}^{(y)}-\eta\,\tau_{zx}^{(y)}\right)\,\mathrm{d}A.
```

## Centroidal beam and equivalent tip load

The beam uses quadratic translations and linear rotations, with both fields
clamped at the root. The centroidal reference line represents the
shear-center displacement as $u_{S,y}=u_y+e\varphi_z$. The corresponding
shear strain includes $e\varphi'_z$. The matrix `S` transfers the
generalized strains to the diagonal section stiffness, while the applied
force is transferred to the centroid by adding its moment about that point.

```julia
S = Matrix{Float64}(I, 6, 6)
S[2, 6] = e
D_section = Diagonal([G * Asx, G * Asy, E * A, E * Ix, E * Iy, G * J])
K = ∫(B' ⋅ (S' * D_section * S) ⋅ B; Γ="beam")

F_tip = [0.0, 1000.0, 0.0]
M_tip = [e, 0.0, 0.0] × F_tip
fu = ∫(U ⋅ F_tip; Γ="load")
fφ = ∫(Φ ⋅ M_tip; Γ="load")
u, φ = solveField(Symmetric(K), SystemVector([fu, fφ]); support)
```

The shear center lies about 29.46 mm from the centroid toward the outside
of the web. The resulting tip deflection is about 0.1610 mm and the twist
is zero to numerical precision. The diagrams use Plots.jl and distinguish
the torsional resultant about the shear center from the moment about the
centroid, which includes $eV_y$.

## Related

- [Thin-walled U-channel cantilever as a shell](u-channel-shell.md)
- [Timoshenko beam structures](timoshenko-beam-structures.md)
- [Prandtl stress-function formulation](prandtl-stress-function.md)
