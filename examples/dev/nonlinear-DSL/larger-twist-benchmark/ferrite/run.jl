# Mixed Q2/Q1 csavarás. Egy szálas próba a megfelelő LLFEM-példával.
# Ferrite mixed terek: https://ferrite-fem.github.io/Ferrite.jl/stable/tutorials/incompressible_elasticity/
# Szabadenergia-alapú deriválás: https://ferrite-fem.github.io/Ferrite.jl/stable/tutorials/hyperelasticity/
using Ferrite, ForwardDiff, StaticArrays, LinearAlgebra, Statistics, Serialization
BLAS.set_num_threads(1)

const E, ν = 200.0, 0.49
const μ, κ = E/(2*(1+ν)), E/(3*(1-2ν))
const DiffResults = ForwardDiff.DiffResults

# z = (vec(∇u), p). Az első és második derivált egyszerre adja a két
# reziduumtagot és a négy tangensblokkot, a szabadenergiából.
function energy(z)
    H = SMatrix{3,3}(ntuple(i -> z[i], Val(9)))
    F = one(H)+H
    p = z[10]
    J = det(F)
    J > 0 || throw(DomainError(J,"Nempozitív deformációs determináns"))
    return μ/2*(sum(abs2,F)/J^(2/3)-3) + p*log(J) - p^2/(2κ)
end

function setup(n)
    grid = generate_grid(Hexahedron, (10n,n,n), Vec((0.,0.,0.)), Vec((10.,1.,1.)))
    iu, ip = Lagrange{RefHexahedron,2}()^3, Lagrange{RefHexahedron,1}()
    dh = DofHandler(grid)
    add!(dh,:u,iu)
    add!(dh,:p,ip)
    close!(dh)
    # A bal lap mindhárom elmozduláskomponensét kinullázzuk. A nodális
    # jelölőmező közvetlenül megadja a szabad ismeretleneket.
    clamped = zeros(ndofs(dh))
    apply_analytical!(clamped,dh,:u,x -> isapprox(x[1],0.;atol=1e-12) ? Vec((1.,1.,1.)) : zero(x))
    free = findall(iszero,clamped)
    qr = QuadratureRule{RefHexahedron}(3)
    fr = FacetQuadratureRule{RefHexahedron}(3)
    # Az egyenes hexaéderek geometriai leképezése Q1. A mezőké Q2/Q1.
    cvu, cvp = CellValues(qr,iu), CellValues(qr,ip)
    fv = FacetValues(fr,iu)
    @assert getnquadpoints(cvu)==27 && getnquadpoints(fv)==9
    ur, pr = dof_range(dh,:u), dof_range(dh,:p)
    nd = ndofs_per_cell(dh)
    z = zeros(10)
    derivatives = DiffResults.HessianResult(z)
    config = ForwardDiff.HessianConfig(energy,derivatives,z)
    return (; grid,dh,free,cvu,cvp,fv,ur,pr,
        right=getfacetset(grid,"right"), K=allocate_matrix(dh),
        r=zeros(ndofs(dh)), f=zeros(ndofs(dh)),
        Ke=zeros(nd,nd), re=zeros(nd), fe=zeros(nd), ue=zeros(nd),
        B=zeros(10,nd), HB=zeros(10,nd), Nu=zeros(3,nd), Tu=zeros(3,nd),
        traction=zeros(3), z, derivatives, config)
end

function assemble_system!(w, U, λ)
    (; K,r,f,Ke,re,fe,ue,B,HB,Nu,Tu,traction,z,cvu,cvp,fv,ur,pr,dh) = w
    assembler = start_assemble(K,r;maxcelldofs_hint=length(ue))
    fill!(f,0.)
    for cell in CellIterator(dh)
        dofs = celldofs(cell)
        ue .= view(U,dofs)
        fill!(Ke,0.); fill!(re,0.)
        reinit!(cvu,cell); reinit!(cvp,cell)
        for q in 1:getnquadpoints(cvu)
            # B a nodális (u,p) értékeket (vec(∇u),p) értékbe képezi.
            for (i,col) in enumerate(ur)
                G = shape_gradient(cvu,q,i)
                for b in 1:3, a in 1:3
                    B[a+3*(b-1),col] = G[a,b]
                end
            end
            for (i,col) in enumerate(pr)
                B[10,col] = shape_value(cvp,q,i)
            end
            mul!(z,B,ue)
            d = ForwardDiff.hessian!(w.derivatives,energy,z,w.config)
            weight = getdetJdV(cvu,q)
            mul!(re,B',DiffResults.gradient(d),weight,1.)
            mul!(HB,DiffResults.hessian(d),B)
            mul!(Ke,B',HB,weight,1.)
        end
        assemble!(assembler,dofs,Ke,re)
    end
    for facet in FacetIterator(dh,w.right)
        dofs = celldofs(facet)
        ue .= view(U,dofs)
        fill!(Ke,0.); fill!(fe,0.)
        reinit!(fv,facet)
        for q in 1:getnquadpoints(fv)
            X = spatial_coordinate(fv,q,getcoordinates(facet))
            t0 = Vec((0.,-30*(X[3]-.5),30*(X[2]-.5)))
            # t = (I+∇u)*t0. Tu pontosan a követő teher deriváltja.
            for (i,col) in enumerate(ur)
                N = shape_value(fv,q,i)
                dTraction = shape_gradient(fv,q,i) ⋅ t0
                for a in 1:3
                    Nu[a,col] = N[a]
                    Tu[a,col] = dTraction[a]
                end
            end
            mul!(traction,Tu,ue)
            traction .+= t0
            weight = getdetJdV(fv,q)
            mul!(fe,Nu',traction,weight,1.)
            mul!(Ke,Nu',Tu,-λ*weight,1.)
        end
        re .= -λ .* fe
        assemble!(assembler,dofs,Ke,re)
        assemble!(f,dofs,fe)
    end
    return nothing
end

function benchmark(w,n)
    U = zeros(ndofs(w.dh))
    first_assembly = @elapsed assemble_system!(w,U,0.)
    @assert norm(w.r) < 1e-10
    @assert norm(w.K-w.K')/norm(w.K) < 1e-12
    free = w.free
    warmup = @elapsed for _ in 1:2
        assemble_system!(w,U,.01)
        U[free] .-= w.K[free,free] \ w.r[free]
    end
    fill!(U,0.)
    λ, step, rejected = 0., .01, 0
    loads, iterations, residuals = [0.], Int[], Float64[]
    assembly = linear = 0.
    seconds = @elapsed while λ<1.
        trial = min(λ+step,1.)
        old = copy(U)
        converged = false
        print(length(loads),": ",round(100trial;digits=2),"%-(")
        try
            for j in 0:20
                assembly += @elapsed assemble_system!(w,U,trial)
                err = norm(view(w.r,free))/max(norm(trial*w.f),1e-12)
                if err < 1e-7
                    push!(loads,trial); push!(iterations,j); push!(residuals,err)
                    converged = true
                    break
                end
                (j==20 || !isfinite(err)) && break
                j>0 && print(","); print(j+1)
                linear += @elapsed U[free] .-= w.K[free,free] \ w.r[free]
            end
        catch e
            e isa DomainError || rethrow()
        end
        if converged
            λ = trial
            step = min(1.1step,.02)
            println(")✓")
        else
            U .= old
            rejected += 1
            println(")↯")
            step <= 1e-4 && error("Nincs konvergencia a minimális terheléslépéssel.")
            step = max(step/1.3,1e-4)
        end
        flush(stdout)
    end

    points = [(x,y,z) for x in (.25,2.3,5.1,7.7,9.8), y in (.17,.53,.83), z in (.19,.61,.89)]
    evaluation = PointEvalHandler(w.grid,Vec.(vec(points)))
    disp = reshape([[u[i] for i in 1:3] for u in evaluate_at_points(evaluation,w.dh,U,:u)],size(points))
    pressure = reshape(evaluate_at_points(evaluation,w.dh,U,:p),size(points))
    tip = only(evaluate_at_points(PointEvalHandler(w.grid,[Vec((10.,1.,1.))]),w.dh,U,:u))
    pdofs = unique([i for cell in CellIterator(w.dh) for i in view(celldofs(cell),w.pr)])
    return (;name="Ferrite",version=string(Base.pkgversion(Ferrite)),n,order=2,
        free_dofs=length(free),loads,iterations,rejected,residuals,elapsed=seconds,assembly,linear,
        cold_assembly_seconds=first_assembly,warmup_seconds=warmup,points,disp,pressure,
        tip=[tip[i] for i in 1:3], pressure_range=extrema(U[pdofs]))
end

function measure_assembly(w)
    U = zeros(ndofs(w.dh))
    apply_analytical!(U,w.dh,:u,x -> Vec((-.001*x[1],-.03*x[1]*(x[3]-.5),.03*x[1]*(x[2]-.5))))
    apply_analytical!(U,w.dh,:p,x -> .1*x[1]*(x[2]-x[3]))
    λ = .37
    assemble_system!(w,U,λ)
    # A követőteher deriváltját is tartalmazó teljes tangens ellenőrzése.
    d = sin.(1:length(U)); δ = 1e-6
    Kd = w.K*d
    assemble_system!(w,U+δ*d,λ); rp = copy(w.r)
    assemble_system!(w,U-δ*d,λ)
    tangent_error = norm((rp-w.r)/(2δ)-Kd)/norm(Kd)
    @assert tangent_error < 1e-7
    assemble_system!(w,U,λ)
    GC.gc()
    seconds = median([@elapsed assemble_system!(w,U,λ) for _ in 1:9])
    bytes = @allocated assemble_system!(w,U,λ)
    return (;seconds,bytes,tangent_error)
end

n = isempty(ARGS) ? 2 : parse(Int,ARGS[1])
println("Ferrite ",Base.pkgversion(Ferrite),", Julia ",VERSION,", szálak: ",Threads.nthreads()); flush(stdout)
w = setup(n)
result = benchmark(w,n)
println("SUMMARY ", (;result.elapsed,result.assembly,result.linear,result.cold_assembly_seconds,
    result.warmup_seconds,steps=length(result.iterations),corrections=sum(result.iterations),
    result.rejected,result.free_dofs,result.tip,result.pressure_range)); flush(stdout)
micro = measure_assembly(w)
println("ASSEMBLY MICRO ",micro)
serialize("ferrite-result.jls",(;result,micro))
