# Tutorials

Tutorials provide scenario-driven workflows for common LowLevelFEM tasks.

## Available

- [Linear Elasticity (2D)](linear-elasticity-2d.md) – Introduction to static linear elasticity using a structured mesh and Gmsh.
- [Linear Elasticity (2D axisymmetric)](linear-elasticity-2d-axi.md) – Axisymmetric elasticity analysis with rotationally symmetric geometry.
- [Linear Buckling and Prestressed Natural Frequencies](buckling-and-prestressed-modes.md) – Linear buckling load factors and the influence of initial stress on natural frequencies of a 3D column.
- [Transient Elasticity (2D)](transient-elasticity-2d.md) – Time integration of elastic wave propagation and dynamic response.
- [Nonlinear Cantilever Dynamics (HHT)](cantilever-hht-secant-vs-newton.md) – Large-amplitude vibration with secant-stiffness and Newton-type tangent iterations targeting the same internal-force residual.
- [Modal and Buckling Basics](modal-and-buckling.md) – A small exact discrete eigenproblem and links to the complete buckling workflow.
- [Heat Conduction](heat-conduction.md) – Steady-state heat transfer with prescribed temperatures and heat fluxes.
- [Neo-Hookean Torsion (Displacement)](neo-hookean-twist-single-field.md) – Finite-deformation equilibrium under a follower traction using the nonlinear weak-form DSL.
- [Neo-Hookean Torsion (Displacement–Pressure)](neo-hookean-twist-mixed-p-potential.md) – Nearly incompressible Q2/Q1 torsion using a scalar potential and a coupled Newton solve.
- [J2 Plasticity with Spectral Elements](cantilever-sem-plasticity.md) – Loading and unloading a cantilever with material history stored at element GLL points.
- [Weak-Form DSL: Navier-Stokes](multifield-weak-form-dsl.md) – Building coupled PDEs directly from their weak form using compound operators.
- [Timoshenko Beam Structures](timoshenko-beam-structures.md) – Planar Timoshenko beam formulations, including a Gerber beam with MPC-based internal hinges.
- [U-Channel Cantilever (Beam)](u-channel-beam.md) – Section analysis and a Timoshenko beam with the tip force applied through the shear center.
- [Thin-Walled U-Channel Cantilever (Shell)](u-channel-shell.md) – Reissner–Mindlin-type shell kinematics, selective integration, rigid end coupling and stress recovery for a three-dimensional open section.
- [Laminated Composite Shells](laminated-composite-shell.md) – Layerwise integration of rotated orthotropic plies, membrane–bending coupling, and ply-level stress recovery under combined tension and bending.
- [Displacement Recovery from Strain](strain-displacement-relation.md) – Reconstructing displacement fields from measured strains using a least-squares approach.
- [Torsion of a prismatic bar using the Prandtl stress function](prandtl-stress-function.md) – Solving Saint-Venant torsion using the Prandtl stress function formulation.
- [Gauss's Divergence Theorem](gauss-theorem.md) – Verifying the divergence theorem using surface and volume integration on a solid torus.
- [Stokes' Theorem](stokes-theorem.md) – Comparing circulation and curl flux using line and surface integration on a spherical octant.
- [Space–Time FEM for Elastic Wave Propagation](space-time-FEM.md) – Solving a one-dimensional elastic impact problem by treating time as an additional finite-element coordinate.
- [Contact Mechanics](contact-mechanics.md) – Frictionless contact analysis using penalty and Lagrange-multiplier formulations in two and three dimensions.
- [Legacy Example Gallery](legacy-examples.md) – Collection of additional examples covering a wide range of finite element applications.

## Focused formulation guides

- [Scalar diffusion, reaction and advection](poisson-and-custom-operators.md)
- [Nonlinear formulations and constitutive conventions](nonlinear-large-deformation.md)

Exact signatures and legacy migration information are in the
[API topic map](../reference/index.md).
