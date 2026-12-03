function ψ(F, p)
    J = det(F)
    J > 0 || throw(DomainError(J, "Nempozitív deformációs determináns"))
    μ/2*(sum(abs2,F)/J^(2/3)-3) + p*log(J) - p^2/(2κ)
end

P = Nonlinear((g,p) -> ForwardDiff.gradient(
    h -> ψ(I + transpose(reshape(h,3,3)), p), g))
c = Nonlinear((g,p) -> ForwardDiff.derivative(
    q -> ψ(I + transpose(reshape(g,3,3)), q), p));