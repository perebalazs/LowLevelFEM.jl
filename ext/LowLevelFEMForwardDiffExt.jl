module LowLevelFEMForwardDiffExt

using LowLevelFEM
import ForwardDiff

LowLevelFEM._nonlinear_jacobian(f, x::AbstractVector) = ForwardDiff.jacobian(f, x)

end
