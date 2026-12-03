uh, ph = FEFunction(X,x)
results = (; cells=num_cells(Ω), free_dofs=num_free_dofs(X), jacobian_mode,
    accepted_steps=length(iterations), rejected_steps=rejected,
    newton_corrections=sum(iterations), max_relative_residual=maximum(residuals),
    tip_corner_displacement=uh(Point(L,1.0,1.0)),
    pressure_range=extrema(get_free_dof_values(ph)),
    cold_assembly_seconds, warmup_seconds, newton_seconds,
    assembly_seconds, linear_seconds, scale_seconds)
@assert last(λs)==1.0 && maximum(residuals)<tol
results
