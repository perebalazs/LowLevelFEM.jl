@testset "Gmsh: prism traces on triangular and quadrangular faces" begin
    with_test_gmsh() do
        gmsh.model.add("prism")
        body = gmsh.model.addDiscreteEntity(3)
        skin = gmsh.model.addDiscreteEntity(2)
        xyz = [0.,0.,0., 1.,0.,0., 0.,1.,0., 0.,0.,1., 1.,0.,1., 0.,1.,1.]
        gmsh.model.mesh.addNodes(3, body, collect(1:6), xyz)
        gmsh.model.mesh.addElementsByType(body, 6, [1], collect(1:6))
        gmsh.model.mesh.addElementsByType(skin, 2, [2], [3,2,1])
        gmsh.model.mesh.addElementsByType(skin, 3, [3], [2,5,4,1])
        gmsh.model.addPhysicalGroup(3, [body], -1, "body")
        gmsh.model.addPhysicalGroup(2, [skin], -1, "skin")
        P = Field([Material("body")]; type=:ScalarField, dim=3)
        volume = ScalarField(P, "body", (x,y,z) -> 1 + x + 2y + 4z)
        trace = elementsToElements(volume; onPhysicalGroup="skin")
        faces = Dict(zip(trace.numElem, vec.(trace.A)))
        @test faces[2] ≈ [3,2,1]
        @test faces[3] ≈ [2,6,5,1]
    end
end

@testset "Gmsh: embedded FLTK support" begin
    with_test_gmsh() do
        @test LowLevelFEM._require_gmsh_gui() === nothing
    end
end
