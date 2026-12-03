λ_load = Ref(0.0)
external((u,p),(v,q)) = ∫(v⋅(t∘(∇(u),t₀)))*dΓ
res((u,p),(v,q)) = ∫(∇(v)⊙(P∘(∇(u),p))+q*(c∘(∇(u),p)))*dΩ -
                   λ_load[]*external((u,p),(v,q))

function jac((u,p),(du,dp),(v,q))
    tangent, coupling, pressure = A∘(∇(u),p), B∘(∇(u),p), D∘(∇(u),p)
    ∫(∇(v)⊙(tangent⊙∇(du)) + (∇(v)⊙coupling)*dp +
      q*(coupling⊙∇(du)) + q*pressure*dp)*dΩ -
      λ_load[]*(∫(v⋅(dt∘(∇(du),t₀)))*dΓ)
end

jacobian_mode = :local  # :local vagy :fe_ad
@assert jacobian_mode in (:local,:fe_ad)
op = jacobian_mode == :local ? FEOperator(res,jac,X,Y) : FEOperator(res,X,Y)
op_ext = FEOperator(external,X,Y);
