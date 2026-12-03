x₀ = zeros(num_free_dofs(X))
λ_load[] = 0.0
println("Első összeállítás és fordítás..."); flush(stdout)
started = time()
r, K = residual_and_jacobian(op,FEFunction(X,x₀))
cold_assembly_seconds = time()-started
@assert norm(r)<1e-10
@assert norm(K-K')/norm(K)<1e-12

started = time()
let x=copy(x₀)
    λ_load[] = 0.01
    for _ in 1:2
        xh = FEFunction(X,x)
        residual_and_jacobian!(r,K,op,xh)
        residual(op_ext,xh)
        x = x-K\r
    end
end
warmup_seconds = time()-started
λ_load[] = 0.0
(; cold_assembly_seconds, warmup_seconds)
