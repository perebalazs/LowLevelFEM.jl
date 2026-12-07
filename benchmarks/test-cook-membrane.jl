include("common.jl")

function cook_tip(n)
    gmsh.model.add("cook-$n")
    geo = gmsh.model.geo
    corners = [geo.addPoint(x,y,0.0) for (x,y) in ((0,0),(48,44),(48,60),(0,44))]
    edges = [geo.addLine(corners[i],corners[mod1(i+1,4)]) for i in 1:4]
    surface = geo.addPlaneSurface([geo.addCurveLoop(edges)])
    geo.synchronize()
    gmsh.model.addPhysicalGroup(2,[surface],-1,"body")
    gmsh.model.addPhysicalGroup(1,[edges[4]],-1,"left")
    gmsh.model.addPhysicalGroup(1,[edges[2]],-1,"right")
    for edge in edges
        gmsh.model.mesh.setTransfiniteCurve(edge,n+1)
    end
    gmsh.model.mesh.setTransfiniteSurface(surface,"Left",corners)
    gmsh.model.mesh.setRecombine(2,surface)
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)

    mat = Material("body"; E=1.0, ν=1/3)
    U = Field([mat]; type=:VectorField, dim=2, fieldName=:u)
    B = SymGrad(U)
    K = ∫(B ⋅ D(:PlaneStress,mat) ⋅ B; threads=1)
    f = ∫(U ⋅ [0.0,1/16]; Γ="right", threads=1)
    support = [BoundaryCondition("left"; field=U, ux=0.0, uy=0.0)]
    u = solveField(K,f; support)
    return probe(u,48.0,52.0,0.0)[2]
end

function cook_membrane()
    reference = 23.9642
    errors = map((4,8,16)) do n
        uy = cook_tip(n)
        @printf("  %2d × %2d Q2 elements: u_y(48,52) = %.8f\n", n,n,uy)
        return abs(uy/reference-1)
    end
    println("  Published numerical reference u_y(48,52) = $reference")
    check_limit("fine-grid relative error [%]",100*last(errors),0.6)
    check_limit("fine/coarse error ratio",last(errors)/first(errors),0.5)
end

run_benchmark(cook_membrane,"Cook membrane")
