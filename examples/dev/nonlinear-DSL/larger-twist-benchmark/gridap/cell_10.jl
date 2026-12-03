loadSteps, maxiter, tol = 100, 20, 1e-7
Δλ_min, Δλ_max = 1e-4, 2.0/loadSteps
started = time()
x, xx, λs, iterations, residuals, rejected, assembly_seconds, linear_seconds, scale_seconds = let
    x = copy(x₀)
    xx, λs = [copy(x)], [0.0]
    iterations, residuals, rejected = Int[], Float64[], 0
    λ, Δλ = 0.0, 1.0/loadSteps
    ta, tl, tf = 0.0, 0.0, 0.0
    while λ < 1.0
        λ_trial = min(λ+Δλ,1.0)
        λ_load[] = λ_trial
        x_old, converged = copy(x), false
        print(length(λs),": ",round(100λ_trial;digits=2),"%-(")
        try
            for j in 0:maxiter
                xh = FEFunction(X,x)
                began = time()
                residual_and_jacobian!(r,K,op,xh)
                ta += time()-began
                began = time()
                f = residual(op_ext,xh)
                tf += time()-began
                err = norm(r)/max(norm(λ_trial*f),1e-12)
                if err < tol
                    converged = true
                    push!(iterations,j); push!(residuals,err)
                    break
                end
                (j == maxiter || !isfinite(err)) && break
                j > 0 && print(",")
                print(j+1)
                began = time()
                Δx = -(K\r)
                tl += time()-began
                x = x+Δx
            end
        catch e
            e isa DomainError || rethrow()
        end
        if converged
            λ = λ_trial
            push!(xx,copy(x)); push!(λs,λ)
            Δλ = min(1.1Δλ,Δλ_max)
            println(")✓")
        else
            x = x_old
            rejected += 1
            println(")↯")
            Δλ <= Δλ_min && error("Nincs konvergencia a minimális terheléslépéssel.")
            Δλ = max(Δλ/1.3,Δλ_min)
        end
        flush(stdout)
    end
    x,xx,λs,iterations,residuals,rejected,ta,tl,tf
end
newton_seconds = time()-started;
