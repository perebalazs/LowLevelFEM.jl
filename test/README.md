# Test suite

Run from the package root with the existing project environment:

```sh
julia --project=. --threads=2 test/runtests.jl
```

`test/runtests.jl` remains the entry point for `Pkg.test()` too. The test
dependencies are already declared by the package; this suite adds none.

The runner always executes two separately named groups:

- **Modern architecture (DSL):** field data and operators, weak-form assembly,
  multifield systems, boundary conditions/MPC, `solveField`, `solveEigen`,
  contact and invalid inputs. FEM matrices and loads use the `∫` DSL.
- **Legacy:** old elasticity assembly/solves and compatibility comparisons.
  These files can eventually be removed together with their runner includes.

`test_gmsh_compat.jl` checks the same prism's triangular and quadrangular
traces and verifies that the bundled library includes FLTK. It checks the
build options without opening a window, so it also runs on headless CI.

Each modern file owns one theme. `test_parameterintegration.jl` checks
scalar, field and mixed-matrix quadrature, layered stiffness moments,
metadata compatibility and missing elementwise coefficients in weak forms. `test_multifield.jl` covers block algebra and
coupled solving; `test_boundary_conditions.jl` owns the combined coordinate/MPC
regressions. Eigen constraints are also exercised through `solveEigen` because
modal reconstruction has a different contract from a static solve.

`test_mechanics_benchmarks.jl` checks the first three axial frequencies of
a clamped-free rod against the analytical rod solution. It compares the
first three bending frequencies of a slender plane-stress strip with the
Euler–Bernoulli beam limit. A finite,
homogeneous Neo-Hookean deformation checks the residual and tangent action
against the analytical first Piola traction and its derivative.

The spectral tests check local and global transformations, direct collocated
mass and stiffness on curved hexahedra, Gauss basis invariance, mixed-order
forms, constraints and GLL material histories. `test_spectral_waves.jl`
checks axial frequencies under mesh refinement, time-step convergence on an
assembled mode, and a traveling wave against the analytical periodic solution.

`test_energyFunctional.jl` checks deferred integrals, selective quadrature,
AD work, constraints and the linear solve. `test_energy_mixed.jl` compares
single-field and mixed Neo-Hookean variations with immediate assembly,
directional differences and an exact finite stretch. `test_nonlinear_solve.jl`
checks residual-based backtracking, load cutbacks, changing prescribed
displacements and direct weak-form callbacks. `test_newton_state.jl` checks
per-field convergence after order reduction and MPC projection in FEM and
SEM, as well as material history across rejected trials and load cutbacks.

`test_energy_material.jl` loads the optional Tensors extension and checks a
coupled anisotropic law against analytic stress/tangent values, finite
differences in engineering Green strain, and an affine DSL energy.
`test_solver_extensions.jl` checks authoritative symmetric/Hermitian triangles,
multiple integer right-hand sides, and explicit iterative nonconvergence in
both standalone and transient solves.

`helpers.jl` provides isolated Gmsh fixtures and numerical assertions. Models use
explicit small mesh sizes. Parallel checks use `threads=:auto` against
`threads=1`; a process with at least two Julia threads exercises both paths.
Single-threaded execution remains supported. Eigenvectors are checked by
residuals, normalization and constraints, without assuming signs or a particular
basis in a repeated eigenspace. ARPACK cases supply deterministic start vectors.

Independent references include exact P1 element matrices, polynomial static
solutions, constant-strain energies, the two-element eigenvalue λ=12, and flat
contact gaps, interface matrices and a finite-penalty compression solution.

The old plane-stress reference and tolerance, integration values 4/4.5/1 and
stored-column values 4/8, unit load resultants, solver/transformation regressions,
and development eigen spectra are retained. The old cube smoke model now uses
two elements per direction. Backward-compatible solver keywords and the
legacy/DSL stiffness comparison live only in `legacy/`.

Checks promoted from `examples/dev/eigen/` are adapted to field-valued default
output and explicit `output=:raw`. Eigen field copy/conversion/persistence checks
belong to `test_fields.jl`; invalid inputs belong to `test_validation.jl`.
Contact tests target `ContactGap` weak forms, not obsolete notebook members.

Transient suites cover CDM, HHT and FDM, moving supports, reduced spaces,
coordinates, MPCs and operator callbacks. `test_transient_save.jl` compares
thinned output against full histories across direct/iterative backends,
CDM schemes, callback states, short runs, nondivisible intervals and strides
larger than the run. It also checks `save_every=1`, parameter validation and
synchronized multifield metadata. Multiple static RHS columns and stored-column
selection additionally exercise field representation. Temporary
persistence files use `mktempdir`; tests do not write into the package sources.

## Operator regression conventions

`TensorDiv` uses the full nine-component, column-major `TensorField` storage in
both 2D and 3D. Nonsymmetric affine tensors test the component mapping through
CSC/IJV assembly and serial/automatic threading. The original reference
energies 5 and 155 are retained, with an additional 2D reference of 26.

`SymGrad` follows the documented engineering strain order
`[xx, yy, zz, xy, yz, zx]`, consistent with `VOIGT3D`. Unequal shear coefficients
give the reference energy 112. The three formerly broken expectations are
ordinary passing tests after the operator fixes in `src/multifield/`.

Custom 3D coefficient matrices prepared for the former `SymGrad` order
`[xx, yy, zz, xy, xz, yz]` need the corresponding row and column permutation:
`p = [1, 2, 3, 4, 6, 5]; D_new = D_old[p, p]`. Isotropic `D(:Solid, mat)` is
unchanged by this permutation.

## Tutorial notebook integration checks

The core suite checks small numerical models. Notebook execution is a separate,
opt-in integration check and does not increase normal `runtests.jl` runtime.
It uses the existing Julia environment and Python 3's standard library, without
IJulia, nbconvert, pip packages, or package installation. Run from the package root:

```sh
python3 test/run_tutorials.py --list
python3 test/run_tutorials.py
python3 test/run_tutorials.py buckling_and_prestressed_modes.ipynb
python3 test/run_tutorials.py --all --timeout 900
```

The catalog comes from notebook links in `docs/src/tutorials/`. The default run
covers the plane-stress and coupled-beam tutorials, including postprocessing.
It adds analytical plane-stress checks and beam equilibrium/constraint checks.
Other selected notebooks are checked for successful cell execution; additional
numerical checks can be registered in `tutorial_checks.jl`. `--all` can be
expensive, especially for 3D contact and curved high-order meshes. Transient
elasticity and space-time dynamics are explicitly excluded from this scope.

Each notebook runs in a fresh Julia process with notebook-style soft scope,
fixed RNG seed, copied input assets and a temporary working directory. The
original notebooks and geometry files are not edited. Cells execute in stored
order, with original cell numbers in the logs. Only explicit preprocessor,
postprocessor and `gmsh.fltk.run()` GUI-opening calls are replaced with logged
headless no-ops; view creation and numerical postprocessing still execute.
This does not verify the GUI's appearance or behavior.

Failures/timeouts produce a nonzero exit status. Logs, copied inputs and a JSON
report are retained in the printed temporary report directory, with excluded
and unselected notebooks listed explicitly. Missing optional packages or stale
notebook APIs are failures; the runner does not install packages or silently
skip numerical cells. Use `--julia /path/to/julia` to select an existing runtime.

## Precompile latency diagnostics

`src/LowLevelFEM.jl` warms representative DSL workflows on tiny meshes during
package precompilation: scalar/elastic/compound forms, field coefficients,
mixed reduced-order systems, MPC/local coordinates, direct eigenmodes, contact
geometry/assembly and shared field postprocessing. GUI, persistence, transient
solvers and optional solver/AD package imports are outside this base workload.
The native Gmsh session is cleaned up in `finally`; importing the cached package
does not initialize Gmsh or replace an existing model.

Legacy elasticity is a separate guarded workload. To omit it on the next cache
build, change `_PRECOMPILE_LEGACY = true` to `false` in `src/LowLevelFEM.jl`.
This is a source-level precompile switch, not a runtime environment variable.

The diagnostic below uses only existing dependencies. Run every scenario in a
fresh Julia process from the package root:

```sh
julia --startup-file=no --project=. --threads=2 test/precompile_latency.jl dsl
julia --startup-file=no --project=. --threads=2 test/precompile_latency.jl mixed
julia --startup-file=no --project=. --threads=2 test/precompile_latency.jl eigen
julia --startup-file=no --project=. --threads=2 test/precompile_latency.jl contact
julia --startup-file=no --project=. --threads=2 test/precompile_latency.jl fields
julia --startup-file=no --project=. --threads=2 test/precompile_latency.jl legacy
```

Output includes package load time and per-stage first/second call times, with
JIT/recompilation counters. Later stages share earlier stages' compiled code;
compare identical scenario order and Julia flags. These are developer timings,
not machine-dependent CI pass/fail limits. Optional backends and user-defined
function types may still require their own first-call compilation.

One local comparison on Julia 1.13.3 with two threads (seconds, first calls):

| Stage | Previous workload | Revised workload |
| --- | ---: | ---: |
| Scalar diffusion | 1.195 | 0.013 |
| ScalarField coefficient | 1.045 | 0.014 |
| Compound DSL form | 5.576 | 0.023 |
| Direct eigenmodes | 6.257 | 0.126 |
| Contact geometry | 5.315 | 0.033 |
| Contact penalty assembly | 3.144 | 0.081 |
| Vector gradient | 0.748 | 0.012 |

A forced package cache build was also checked using an isolated temporary
depot with the existing dependency depot as fallback: 359 s before and 161 s
after in this local sample. The native image grew from 63.1 MB to 85.2 MB.
Build times and file sizes are observations, not portability or speed guarantees.
