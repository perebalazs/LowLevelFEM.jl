function ψ(F,p)
    J = det(F)
    J > 0 || throw(DomainError(J,"Nempozitív deformációs determináns"))
    μ/2*((F⊙F)/J^(2/3)-3) + p*log(J) - p^2/(2κ)
end

P(H,p) = TensorValue(ForwardDiff.gradient(
    M -> ψ(one(H)+transpose(TensorValue(M)),p),get_array(H)))
c(H,p) = ForwardDiff.derivative(q -> ψ(one(H)+transpose(H),q),p)
A(H,p) = HighOrderTensorValue(reshape(ForwardDiff.hessian(
    M -> ψ(one(H)+transpose(TensorValue(M)),p),get_array(H)),3,3,3,3))
B(H,p) = TensorValue(ForwardDiff.derivative(q -> get_array(P(H,q)),p))
D(H,p) = ForwardDiff.derivative(q -> c(H,q),p)

t₀ = CellField(x -> VectorValue(0.0,-30.0*(x[3]-0.5),30.0*(x[2]-0.5)),Γ)
t(H,t0) = (one(H)+transpose(H))⋅t0
dt(dH,t0) = transpose(dH)⋅t0;
