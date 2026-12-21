module LowLevelFEMForwardDiffExt

using LowLevelFEM
import ForwardDiff
using PrecompileTools: @setup_workload, @compile_workload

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

function LowLevelFEM._potential_variations!(ws::NonlinearADWorkspace, f::LowLevelFEM._NLPotentialFunction, x)
    result = ForwardDiff.hessian!(ws.result, f, x, ws.config)
    return ForwardDiff.DiffResults.value(result), ForwardDiff.DiffResults.gradient(result),
           ForwardDiff.DiffResults.hessian(result)
end

function LowLevelFEM._potential_gradient_workspace(f::LowLevelFEM._NLPotentialFunction, x::AbstractVector)
    return NonlinearADWorkspace(ForwardDiff.GradientConfig(f, x), similar(x))
end

function LowLevelFEM._potential_gradient!(ws::NonlinearADWorkspace, f, x)
    return ForwardDiff.gradient!(ws.result, f, x, ws.config)
end

if LowLevelFEM._PRECOMPILE_NEW
    @setup_workload begin
        if gmsh.isInitialized() == 0
            gmsh.initialize()
            try
                gmsh.option.setNumber("General.Terminal", 0)
                structured_box_mesh(n=1, order=2)
                mat = Material("body")
                U = Field([mat]; type=:VectorField, dim=3, fieldName=:u)
                Q = Field([mat]; type=:ScalarField, dim=3, fieldName=:p, reducedOrder=true)
                u = vectorField(U, "body", [0.0, 0.0, 0.0])
                p = scalarField(Q, "body", 0.0)
                cache = AssemblyCache()
                C = ConstitutiveMatrix(:Solid, mat)
                traction = [0, -1, 0]
                @compile_workload begin
                    strain = Potential(e -> e' * C * e / 2)
                    work = Potential(v -> v' * traction)
                    Π = ∫(strain(SymGrad(U)); Ω="body", threads=1) -
                        ∫(work(U); Γ="right", threads=1)
                    Π(u)
                    δ(Π)(u)
                    δ2(Π)(u)
                    δ_δ2(Π)(u)
                    variations(Π, u)

                    B = SymGrad(U)
                    stress = Nonlinear(e -> C * e + sum(abs2, e) * e)
                    ∫(B' ⋅ stress(B(u)); Ω="body", threads=1)

                    # A quadratic mixed density exercises the four tangent blocks.
                    energy = Potential((g, p) -> sum(abs2, g)/2 + p*(g[1]+g[5]+g[9]) - p^2/2)
                    ∫(energy(Grad(U)(u), Q(p)); Ω="body", cache, threads=1)
                    mixed = ∫(energy(Grad(U), Q); Ω="body", cache, threads=1)
                    variations(mixed, u, p)

                    # Compile both test operators and all four mixed blocks.
                    mixed_stress = Nonlinear((e, p) -> C * e + p * [1, 1, 1, 0, 0, 0])
                    pressure = Nonlinear((e, p) -> e[1] + e[2] + e[3] - p)
                    form = B' ⋅ mixed_stress(B(u), Q(p)) + Q ⋅ pressure(B(u), Q(p))
                    ∫(form; Ω="body", threads=1)
                    ∫(form; Ω="body", cache, threads=1)
                end
            finally
                gmsh.finalize()
            end
        end
    end
end

end
