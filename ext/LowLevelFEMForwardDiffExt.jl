module LowLevelFEMForwardDiffExt

using LowLevelFEM
import ForwardDiff

LowLevelFEM.Gradient(ψ, F::AbstractArray{<:Real}) = ForwardDiff.gradient(ψ, F)
LowLevelFEM.Derivative(ψ, p::Real) = ForwardDiff.derivative(ψ, p)

struct NonlinearADWorkspace{C,R}
    config::C
    result::R
end

function LowLevelFEM._nonlinear_ad_workspace(f,x::AbstractVector)
    y=collect(f(x))
    result=ForwardDiff.DiffResults.JacobianResult(y,x)
    config=ForwardDiff.JacobianConfig(f,x)
    return NonlinearADWorkspace(config,result)
end

function LowLevelFEM._nonlinear_value_jacobian!(ws::NonlinearADWorkspace,f,x)
    result=ForwardDiff.jacobian!(ws.result,f,x,ws.config)
    return ForwardDiff.DiffResults.value(result),ForwardDiff.DiffResults.jacobian(result)
end

function LowLevelFEM._nonlinear_ad_workspace(f::LowLevelFEM._NLPotentialFunction, x::AbstractVector)
    result = ForwardDiff.DiffResults.HessianResult(x)
    config = ForwardDiff.HessianConfig(f, result, x)
    return NonlinearADWorkspace(config, result)
end

function LowLevelFEM._nonlinear_value_jacobian!(ws::NonlinearADWorkspace, f::LowLevelFEM._NLPotentialFunction, x)
    result = ForwardDiff.hessian!(ws.result, f, x, ws.config)
    return ForwardDiff.DiffResults.gradient(result), ForwardDiff.DiffResults.hessian(result)
end

end
