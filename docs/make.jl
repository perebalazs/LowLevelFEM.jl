using Pkg
Pkg.activate(@__DIR__)
Pkg.develop(PackageSpec(path=joinpath(@__DIR__, "..")))
push!(LOAD_PATH, joinpath(@__DIR__, "../src"))
using Documenter
using LowLevelFEM

const DOC_PAGES = [
    "Home" => "index.md",
    "Getting Started" => [
        "Overview" => "getting-started/index.md",
        "Installation" => "getting-started/installation.md",
        "First Problem" => "getting-started/first-problem.md",
        "Mesh and Physical Groups" => "getting-started/mesh-and-physical-groups.md",
        "Fields and Results" => "getting-started/fields-and-results.md",
    ],
    "Tutorials" => [
        "Overview" => "tutorials/index.md",
        "Linear Elasticity (2D)" => "tutorials/linear-elasticity-2d.md",
        "Linear Elasticity (2D axisymmetric)" => "tutorials/linear-elasticity-2d-axi.md",
        "Transient Elasticity (2D)" => "tutorials/transient-elasticity-2d.md",
        "Nonlinear Cantilever Dynamics (HHT)" => "tutorials/cantilever-hht-secant-vs-newton.md",
        "Linear Buckling and Prestressed Natural Frequencies" => "tutorials/buckling-and-prestressed-modes.md",
        "Modal and Buckling Basics" => "tutorials/modal-and-buckling.md",
        "Heat Conduction" => "tutorials/heat-conduction.md",
        "Scalar Diffusion, Reaction and Advection" => "tutorials/poisson-and-custom-operators.md",
        "Nonlinear Formulations with the DSL" => "tutorials/nonlinear-large-deformation.md",
        "Neo-Hookean Torsion (Displacement)" => "tutorials/neo-hookean-twist-single-field.md",
        "Neo-Hookean Torsion (Displacement–Pressure)" => "tutorials/neo-hookean-twist-mixed-p-potential.md",
        "J2 Plasticity with Spectral Elements" => "tutorials/cantilever-sem-plasticity.md",
        "Multifield Weak-Form DSL - Navier-Stokes" => "tutorials/multifield-weak-form-dsl.md",
        "Timoshenko Beam Structures" => "tutorials/timoshenko-beam-structures.md",
        "U-Channel Cantilever (Beam)" => "tutorials/u-channel-beam.md",
        "Thin-Walled U-Channel Cantilever (Shell)" => "tutorials/u-channel-shell.md",
        "Laminated Composite Shells" => "tutorials/laminated-composite-shell.md",
        "Displacement Recovery from Strain" => "tutorials/strain-displacement-relation.md",
        "Torsion of a prismatic bar using the Prandtl stress function" => "tutorials/prandtl-stress-function.md",
        "Gauss's Divergence Theorem" => "tutorials/gauss-theorem.md",
        "Stokes' Theorem" => "tutorials/stokes-theorem.md",
        "Space–Time FEM for Elastic Wave Propagation" => "tutorials/space-time-FEM.md",
        "Contact Mechanics" => "tutorials/contact-mechanics.md",
        "Legacy Example Gallery" => "tutorials/legacy-examples.md",
    ],
    "Manual" => [
        "Overview" => "manual/index.md",
        "Core Types" => "manual/core-types.md",
        "Boundary Conditions and Loads" => "manual/boundary-and-loads.md",
        "Assembly and Solvers" => "manual/assembly-and-solvers.md",
        "Postprocessing and Visualization" => "manual/postprocessing-and-visualization.md",
        "Operators and Fields" => "manual/operators-and-fields.md",
        "Coordinate Systems" => "manual/coordinate-systems.md",
        "Performance and Parallel" => "manual/performance-and-parallel.md",
        "Troubleshooting" => "manual/troubleshooting.md",
    ],
    "API Reference" => [
        "Overview" => "reference/index.md",
        "Preprocessing" => "reference/preprocessing.md",
        "Fields" => "reference/fields.md",
        "Operators" => "reference/operators.md",
        "Field Calculus" => "reference/field-calculus.md",
        "Parameter Integration" => "reference/parameter-integration.md",
        "Boundary Conditions, MPC and Coordinates" => "reference/boundary-conditions.md",
        "Multifield" => "reference/multifield.md",
        "Solution and Eigenproblems" => "reference/solution.md",
        "Constitutive Models" => "reference/constitutive.md",
        "Time Integration" => "reference/transient.md",
        "Linear" => "reference/linear.md",
        "Nonlinear" => "reference/nonlinear.md",
        "Heat" => "reference/heat.md",
        "Poisson (Legacy Single-Field)" => "reference/poisson.md",
        "Contact" => "reference/contact.md",
        "Postprocessing" => "reference/postprocessing.md",
        "Extra" => "reference/extra.md",
        "Engineering API, DSL and Legacy Assembly" => "reference/legacy.md",
        "Public API Audit" => "reference/api-audit.md",
    ],
    "Explanations" => [
        "Overview" => "explanations/index.md",
        "Weak-Form DSL Design" => "explanations/weak-form-dsl-design.md",
        "Nodal vs Element Fields" => "explanations/nodal-vs-element-fields.md",
        "Matrix-Level Workflow" => "explanations/matrix-level-workflow.md",
    ],
    "News & Updates" => "news/index.md",
]

# HTML dokumentáció
makedocs(
    sitename = "LowLevelFEM",
    authors = "Balázs Pere",
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        collapselevel = 1,
        sidebar_sitename = false,
        # thresholds are in BYTES (integers)
        size_threshold_warn = 300_000,  # ~293 KiB
        size_threshold = 600_000,       # ~586 KiB
        assets = [
         "assets/plausible.js",
         "assets/custom.css",
        ]

    ),
    pages = DOC_PAGES,
    doctest = false,
)

deploydocs(
    repo = "github.com/perebalazs/LowLevelFEM.jl.git",
    branch = "gh-pages",
    target = "build",
    devbranch = "main",
    push_preview = true
)
