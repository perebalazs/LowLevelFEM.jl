module LowLevelFEMForwardDiffExt

using LowLevelFEM
import ForwardDiff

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

end
