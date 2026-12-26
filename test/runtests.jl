using LowLevelFEM
using LinearAlgebra
using SparseArrays
using Test
using Arpack
using IterativeSolvers, Preconditioners, IncompleteLU
import Tensors

include("helpers.jl")

@testset "LowLevelFEM.jl" begin
    @testset "Modern architecture (DSL)" begin
        include("test_fields.jl")
        include("test_gmsh_compat.jl")
        include("test_postprocessing.jl")
        include("test_operators.jl")
        include("test_weakforms.jl")
        include("test_coefficient_chains.jl")
        include("test_parameterintegration.jl")
        include("test_multifield.jl")
        include("test_boundary_conditions.jl")
        include("test_solvefield.jl")
        include("test_coordinate_reduction.jl")
        include("test_solver_extensions.jl")
        include("test_energy_material.jl")
        include("test_nonlinearDSL.jl")
        include("test_energyFunctional.jl")
        include("test_energy_mixed.jl")
        include("test_nonlinear_solve.jl")
        include("test_newton_state.jl")
        include("test_nonlinear_coupled.jl")
        include("test_assembly_cache.jl")
        include("test_spectral.jl")
        include("test_spectral_mixed_order.jl")
        include("test_spectral_constraints.jl")
        include("test_spectral_waves.jl")
        include("test_gll_fields.jl")
        include("test_solveeigen.jl")
        include("test_mechanics_benchmarks.jl")
        include("test_transient.jl")
        include("test_transient_remote.jl")
        include("test_rigid_rotation_transformations.jl")
        include("test_transient_modify.jl")
        include("test_transient_save.jl")
        include("test_review_regressions.jl")
        include("test_contact.jl")
        include("test_validation.jl")
        include("test_directional_rect_mesh.jl")
    end
    @testset "Legacy" begin
        include("legacy/test_legacy_elasticity.jl")
        include("legacy/test_legacy_compatibility.jl")
    end
end
