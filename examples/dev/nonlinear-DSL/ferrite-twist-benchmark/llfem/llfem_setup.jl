using LowLevelFEM, ForwardDiff, LinearAlgebra
using IterativeSolvers, IncompleteLU

n, order = 2, 2
structured_box_mesh(lx=10.0, ly=1.0, lz=1.0, n=n, order=order)
mat = Material("body", E=200.0, ν=0.49)
μ, κ = mat.μ, mat.κ
U = Field([mat]; type=:VectorField, dim=3, fieldName=:u)
Q = Field([mat]; type=:ScalarField, dim=3, fieldName=:p,
          reducedOrder=(order == 2))
G = Grad(U)
support = [BoundaryCondition("left"; field=U, ux=0.0, uy=0.0, uz=0.0)]

ty = scalarField(U, "right", (x,y,z) -> -30.0*(z-0.5))
tz = scalarField(U, "right", (x,y,z) ->  30.0*(y-0.5))
t = Nonlinear((g,ty,tz) -> (I + transpose(reshape(g,3,3)))*[0.0,ty,tz]);