# From the repository root:
# julia --project=. -t 4 examples/dev/solveField/benchmark-solvers.jl [mesh_sizes] [samples] [method_regex] [mesh_ordering]
# Example: ... 1 3 'Cholesky|^LU$|IC\(2\)$|IC\((32|64|96)\), RCM|AMG \(SA, rigid, FB\)'
#
# To renumber during mesh setup: ... 1 3 'Cholesky|identity' RCMK
# The timing starts after assembly and boundary-condition elimination.
# Load IterativeSolvers, Preconditioners and IncompleteLU from your Julia environment.
# The same reduced matrix and load are used for every method on each mesh.
using LowLevelFEM
using LinearAlgebra, SparseArrays, Statistics, Printf
using IterativeSolvers, Preconditioners, IncompleteLU

const LLFEM = LowLevelFEM
const AMG = Preconditioners.AMG
const RELTOL = 1e-8
const MAXITER = 4000

function elasticity_model(mesh_size; bandwidth=:none)
    geometry = joinpath(@__DIR__, "iterative.geo")
    if mesh_size == 2
        openGeometry(geometry)
    else
        mktempdir() do directory
            input = joinpath(directory, "refined.geo")
            source = read(geometry, String)
            write(input, replace(source, "MeshSize {:} = 2;" => "MeshSize {:} = $mesh_size;"))
            openGeometry(input)
        end
    end

    mat = Material("body")
    U = Field([mat]; type=:VectorField, dim=3, fieldName=:u, bandwidth)
    K = Symmetric(∫(SymGrad(U) ⋅ D(:Solid, mat) ⋅ SymGrad(U)))
    f = ∫(U ⋅ [0, -1, 0], Γ="hole")
    support = [BoundaryCondition("supp", ux=0, uy=0, uz=0)]
    system = LLFEM.prepare_singlefield_system(K, f, support)
    return U, K, f, support, system
end

function rigid_modes(U, free_dofs)
    coordinates = reshape(nodePositionVector(U).a, 3, :)
    coordinates .-= mean(coordinates; dims=2)
    coordinates ./= maximum(abs, coordinates)

    # The displacement components of a node occupy three consecutive rows.
    modes = zeros(length(coordinates), 6)
    for (node, (x, y, z)) in enumerate(eachcol(coordinates))
        i = 3node - 2
        modes[i,     1] = 1
        modes[i + 1, 2] = 1
        modes[i + 2, 3] = 1
        modes[i + 1, 4] = -z
        modes[i + 2, 4] = y
        modes[i,     5] = z
        modes[i + 2, 5] = -x
        modes[i,     6] = -y
        modes[i + 1, 6] = x
    end
    return modes[free_dofs, :]
end

function free_rcm_order(free_dofs)
    old_tags, new_tags = gmsh.model.mesh.computeRenumbering("RCMK")
    node_rank = similar(new_tags)
    node_rank[old_tags] = new_tags
    return sortperm(free_dofs; by=dof -> (node_rank[cld(dof, 3)], mod1(dof, 3)))
end

function amg_preconditioner(A; candidates=nothing, classical=false, light=false)
    S = dropzeros!(sparse(A))
    if classical
        return AMG.aspreconditioner(AMG.ruge_stuben(S))
    end
    smoother = light ? (;
        presmoother=AMG.GaussSeidel(AMG.ForwardSweep()),
        postsmoother=AMG.GaussSeidel(AMG.BackwardSweep())
    ) : (;)
    return AMG.aspreconditioner(AMG.smoothed_aggregation(S; B=candidates, smoother...))
end

function prepared_solver(A, solver; preconditioner=:auto, options=(;), reltol=RELTOL)
    if solver in (:cg, :gmres)
        return LLFEM.prepare_linear_solver(A; solver, preconditioner,
            solveroptions=(; reltol, maxiter=MAXITER),
            preconditioneroptions=options)
    end
    return LLFEM.prepare_linear_solver(A; solver)
end

function measure(build, b, repeats)
    # Warm up both paths before measuring.
    warm = build()
    LLFEM.solve_prepared_linear_system(warm, b)
    iters = warm.factor === nothing ? string(iterations(warm, b)) : "-"
    warm = nothing

    setup_times = Float64[]
    solve_times = Float64[]
    total_times = Float64[]
    allocations = Int[]
    solution = nothing
    for _ in 1:repeats
        GC.gc()
        setup = @timed build()
        solve = @timed LLFEM.solve_prepared_linear_system(setup.value, b)
        solution = solve.value
        push!(setup_times, setup.time)
        push!(solve_times, solve.time)
        push!(total_times, setup.time + solve.time)
        push!(allocations, setup.bytes + solve.bytes)
    end
    return (; setup=median(setup_times), solve=median(solve_times),
        total=median(total_times), mib=median(allocations) / 2^20, solution, iters)
end

function iterations(prepared, b)
    algorithm = prepared.solver === :cg ? cg : gmres
    pc = prepared.preconditioner === nothing ? (;) : (; Pl=prepared.preconditioner)
    _, history = algorithm(prepared.A, b; log=true, pc..., prepared.solveroptions...)
    return history.iters
end

function compare(A, b, label, build, repeats, reference, energy_ref)
    try
        result = measure(build, b, repeats)
        x = result.solution
        # Always check the original free system, even for an alternative storage format.
        residual = norm(A * x - b) / norm(b)
        error = x - reference
        displacement = norm(error) / norm(reference)
        energy = sqrt(max(0.0, dot(error, A * error)) / energy_ref)
        @printf("%-26s %9.4f %9.4f %9.4f %10.1f %6s %10.2e %10.2e %10.2e\n",
            label, result.setup, result.solve, result.total, result.mib,
            result.iters, residual, displacement, energy)
        flush(stdout)
        return result
    catch err
        if err isa LLFEM.LinearSolveConvergenceError || err isa AssertionError
            println(label, "  ", sprint(showerror, err))
            flush(stdout)
            return nothing
        end
        rethrow()
    end
end

function benchmark(mesh_size, repeats, requested; bandwidth=:none)
    U, K, f, support, system = elasticity_model(mesh_size; bandwidth)
    A, b = system.A, vec(Matrix(system.B))
    modes = rigid_modes(U, system.free_r)
    reference = LLFEM.solve_linear_system(A, b; solver=:cholesky)
    energy_ref = dot(reference, A * reference)
    fill_nnz = nnz(cholesky(A))
    @printf("\nh=%.3g, ndofs=%d, free=%d, nnz(A)=%d, nnz(L)=%d\n",
        mesh_size, ndofs(U), length(b), nnz(parent(A)), fill_nnz)
    @printf("%-26s %9s %9s %9s %10s %6s %10s %10s %10s\n",
        "Method", "setup [s]", "solve [s]", "total [s]", "alloc MiB",
        "iter", "rel.res.", "rel.disp.", "rel.energy")
    flush(stdout)

    cases = [
        "Cholesky" => () -> prepared_solver(A, :cholesky),
        "LU" => () -> prepared_solver(A, :lu),
        "CG (none)" => () -> prepared_solver(A, :cg; preconditioner=:none),
        "CG + Jacobi" => () -> prepared_solver(A, :cg; preconditioner=Diagonal(diag(A))),
        "CG + IC(2)" => () -> prepared_solver(A, :cg),
        "CG + IC(8)" => () -> prepared_solver(A, :cg; options=(memory=8,)),
        "CG + IC(16)" => () -> prepared_solver(A, :cg; options=(memory=16,)),
        "CG + IC(32)" => () -> prepared_solver(A, :cg; options=(memory=32,)),
        "CG + IC(16), RCM" => () -> prepared_solver(A, :cg;
            options=(memory=16, P=free_rcm_order(system.free_r))),
        "CG + IC(32), RCM" => () -> prepared_solver(A, :cg;
            options=(memory=32, P=free_rcm_order(system.free_r))),
        "CG + IC(64), RCM" => () -> prepared_solver(A, :cg;
            options=(memory=64, P=free_rcm_order(system.free_r))),
        "CG + IC(96), RCM" => () -> prepared_solver(A, :cg;
            options=(memory=96, P=free_rcm_order(system.free_r))),
        "CG + IC(16), CSC" => () -> begin
            S = Symmetric(dropzeros!(sparse(A)))
            p = LLFEM._build_preconditioner(Val(:ich), S; preconditioneroptions=(memory=16,))
            prepared_solver(parent(S), :cg; preconditioner=p)
        end,
        "CG + IC(16), rtol=1e-6" => () -> prepared_solver(A, :cg; options=(memory=16,), reltol=1e-6),
        "GMRES + ILU" => () -> prepared_solver(A, :gmres; options=(τ=1e-3 * median(diag(A)),)),
        "CG + AMG (RS)" => () -> prepared_solver(A, :cg; preconditioner=amg_preconditioner(A; classical=true)),
        "CG + AMG (SA)" => () -> prepared_solver(A, :cg; preconditioner=amg_preconditioner(A)),
        "CG + AMG (SA, rigid)" => () -> prepared_solver(A, :cg; preconditioner=amg_preconditioner(A; candidates=modes)),
        "CG + AMG (SA, rigid, FB)" => () -> prepared_solver(A, :cg; preconditioner=amg_preconditioner(A; candidates=modes, light=true)),
    ]
    if bandwidth === :RCMK
        push!(cases, "CG + IC(32), identity" => () -> prepared_solver(A, :cg;
            options=(memory=32, P=1:length(b))))
        push!(cases, "CG + IC(64), identity" => () -> prepared_solver(A, :cg;
            options=(memory=64, P=1:length(b))))
    end
    for (label, build) in cases
        if requested === nothing || occursin(requested, label)
            compare(A, b, label, build, repeats, reference, energy_ref)
        end
    end

    if requested === nothing
        # Smoke-test the same options through the public entry point.
        u_chol = solveField(K, f; support, solver=:cholesky)
        order = free_rcm_order(system.free_r)
        u_cg = solveField(K, f; support, solver=:cg, preconditioner=:ich,
            preconditioneroptions=(memory=32, P=order),
            solveroptions=(reltol=RELTOL, maxiter=MAXITER))
        @printf("solveField CG + IC(32), RCM relative displacement error: %.2e\n",
            norm(u_cg.a - u_chol.a) / norm(u_chol.a))
    end
    return nothing
end

function main(args)
    mesh_sizes = isempty(args) ? [2.0] : parse.(Float64, split(args[1], ','))
    repeats = length(args) < 2 ? 3 : parse(Int, args[2])
    repeats >= 1 || throw(ArgumentError("The repetition count must be positive."))
    filter = length(args) < 3 ? nothing : Regex(args[3])
    bandwidth = length(args) < 4 ? :none : Symbol(args[4])
    bandwidth in (:none, :RCMK) || throw(ArgumentError("Use none or RCMK for mesh ordering."))
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, ", Julia threads=", Threads.nthreads(),
        ", BLAS threads=", BLAS.get_num_threads(), ", AMG=", pkgversion(AMG),
        ", samples per case=", repeats, ", mesh ordering=", bandwidth)
    flush(stdout)
    for mesh_size in mesh_sizes
        benchmark(mesh_size, repeats, filter; bandwidth)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
