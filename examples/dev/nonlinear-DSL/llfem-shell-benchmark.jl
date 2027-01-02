# Run with OPENBLAS_NUM_THREADS=1 julia -t1 -O1 llfem-shell-benchmark.jl
# Median sample (ms, MiB, allocations, GC ms, compilation s), then time range in ms.
using LowLevelFEM, LinearAlgebra, StaticArrays, ForwardDiff
Lx, Ly = 200.0, 80.0
nx, ny = 4, 2
structured_rect_mesh(lx=Lx, ly=Ly, nx=nx, ny=ny, order=2)

surf = "body"
mat = Material(surf)
U = Field([mat]; type=:VectorField, dim=3, fieldName=:u, rhsName=:f)
Φ = Field([mat]; type=:VectorField, dim=3, fieldName=:φ, rhsName=:m);
h=2.5
G12=mat.μ
C=ConstitutiveMatrix(:PlaneStress,mat)
Z=zeros(3,3)
D_mb=[h*C Z; Z (h^3/12)*C]
D_s=Matrix{Float64}(I,2,2)*(5/6*h*G12)
n = normalVector(U,surf)
t1,t2 = tangentVectors(U,surf)
T = [t1[1] t2[1] n[1]
     t1[2] t2[2] n[2]
     t1[3] t2[3] n[3]]
α = 0.1
Cd = α*h*G12

skew(p) = @SMatrix [0 -p[3] p[2]; p[3] 0 -p[1]; -p[2] p[1] 0]

function rotation(p)
    s = dot(p,p)
    if s < 0.01
        a = 1 - s/6 + s^2/120 - s^3/5040 + s^4/362880
        b = 1/2 - s/24 + s^2/720 - s^3/40320 + s^4/3628800
        c = 1/6 - s/120 + s^2/5040 - s^3/362880 + s^4/39916800
        bs = -1/24 + s/360 - s^2/13440 + s^3/907200
        cs = -1/120 + s/2520 - s^2/120960 + s^3/9979200
    else
        θ = sqrt(s)
        a = sin(θ)/θ
        b = 2*(sin(θ/2)/θ)^2
        c = (1-a)/s
        bs = (a/2-b)/s
        cs = (b-3c)/(2s)
    end
    W = skew(p)
    R = I + a*W + b*(W*W)
    J = I - b*W + c*(W*W)
    # A J(p)v vektor p szerinti első deriváltja, rögzített v mellett
    H(v) = b*skew(v) - c*(skew(W*v) + W*skew(v)) +
           2*(-bs*(W*v) + cs*(W*(W*v)))*p'
    R,J,H
end

function local_state(g,φ,T)
    Q = SMatrix{3,3}(T)
    p = Q' * SVector{3}(φ)
    R,J,H = rotation(p)
    F = Q' * (I + transpose(SMatrix{3,3}(g))) * Q
    A = R' * F
    Q,R,J,H,A
end

function forces(g,φ,k,T,C,Cd)
    Q,R,J,H,A = local_state(g,φ,T)
    L = Q' * transpose(SMatrix{3,3}(k)) * Q
    K = J*L
    ε = SVector(A[1,1]-1, A[2,2]-1, A[1,2]+A[2,1])
    κ = SVector(K[2,1], -K[1,2], K[2,2]-K[1,1])
    N1,N2,N12,M1,M2,M12 = C*vcat(ε,κ)
    d = Cd*(A[1,2]-A[2,1])/4

    P = @SMatrix [N1 N12+d 0; N12-d N2 0; 0 0 0]
    M = @SMatrix [-M12 -M2 0; M1 M12 0; 0 0 0]
    m = J'*(cross(P[:,1],A[:,1]) + cross(P[:,2],A[:,2])) +
        H(L[:,1])'*M[:,1] + H(L[:,2])'*M[:,2]
    Fu = Q*R*P*Q'
    Fφ = Q*J'*M*Q'
    vcat(vec(transpose(Fu)), Q*m, vec(transpose(Fφ)))
end

function shear(g,φ,T,C)
    Q,R,J,_,A = local_state(g,φ,T)
    V2,V1 = C*SVector(A[3,2],A[3,1])
    P = @SMatrix [0 0 0; 0 0 0; V1 V2 0]
    m = J'*(cross(P[:,1],A[:,1]) + cross(P[:,2],A[:,2]))
    vcat(vec(transpose(Q*R*P*Q')), Q*m)
end

G, H = Grad(U), Grad(Φ)
cache = AssemblyCache()
mb = let C=SMatrix{6,6}(D_mb), Cd=Cd
    Nonlinear((g,p,k,T)->forces(g,p,k,T,C,Cd); mode=:production)
end
sh = let C=SMatrix{2,2}(D_s)
    Nonlinear((g,p,T)->shear(g,p,T,C); mode=:production)
end

I21 = Matrix{Float64}(I,21,21)
Bmb = I21[:,1:9] ⋅ G + I21[:,10:12] ⋅ Id(Φ) + I21[:,13:21] ⋅ H
Bs = I21[1:12,1:9] ⋅ G + I21[1:12,10:12] ⋅ Id(Φ)

fixed, loaded = "left", "right"
support = [BoundaryCondition(fixed; field=U, ux=0, uy=0, uz=0),
           BoundaryCondition(fixed; field=Φ, φx=0, φy=0, φz=0)]

F = 200.0
width = ∫(U, loaded, (x,y,z) -> 1.0)
f = ∫(U ⋅ [0.,0.,-F/width]; Γ=loaded)
φ0 = vectorField(Φ, surf, [0.,0.,0.]);

u0 = vectorField(U,surf,[0.,0.,0.])
loadvec = SystemVector([f,φ0])
function equilibrium(λ,u,φ)
    rm,Km = ∫(Bmb' ⋅ mb(G(u),Φ(φ),H(φ),T); Γ=surf, gauss=:full, cache)
    rs,Ks = ∫(Bs' ⋅ sh(G(u),Φ(φ),T); Γ=surf, gauss=:reduced, cache)
    rm + rs - λ*loadvec, Km + Ks
end
r0,K0 = equilibrium(0.,u0,φ0)
uL,φL = solveField(K0,loadvec; support)
@show VERSION Sys.CPU_NAME C size(K0.A)
ψm=let C=SMatrix{6,6}(D_mb),Cd=Cd
 function density(g,φ,k,T)
    Q,R,J,_,A=local_state(g,φ,T)
    K=J*(Q'*transpose(SMatrix{3,3}(k))*Q)
    e=SVector(A[1,1]-1,A[2,2]-1,A[1,2]+A[2,1],K[2,1],-K[1,2],K[2,2]-K[1,1])
    d=(A[1,2]-A[2,1])/2
    (dot(e,C*e)+Cd*d^2)/2
 end
end
ψs=let C=SMatrix{2,2}(D_s)
 function density(g,φ,T)
    _,_,_,_,A=local_state(g,φ,T)
    γ=SVector(A[3,2],A[3,1])
    dot(γ,C*γ)/2
 end
end
pc=AssemblyCache()
Π=∫(Potential(ψm;mode=:production)(G,Φ,H,T); Γ=surf, gauss=:full,cache=pc)+∫(Potential(ψs;mode=:production)(G,Φ,T);Γ=surf,gauss=:reduced,cache=pc)
function pot(λ,u,φ)
 E,r,K=variations(Π,u,φ)
 r-λ*loadvec,K
end
runmodel(fun)=solveField(fun;initial=(u0,φ0),support, nonlinear=true, steps=4,line_search=false,atol=1e-7, return_info=true)
function timing(f,n)
 f()
 GC.gc()
 ts=map(1:n) do _
 t=@timed f()
 (t.time*1000,t.bytes/2^20,Base.gc_alloc_count(t.gcstats),t.gctime*1000,t.compile_time)
 end
 println(sort(ts)[n÷2+1], " range ", extrema(first,ts))
 flush(stdout)
end
println("Weak form: assembly, solve")
a=runmodel(equilibrium)
u,p=a.solution
@show [s.iterations for s in a.history] ∫(U,loaded,u[3])/width
timing(()->equilibrium(1.,u,p),11)
timing(()->runmodel(equilibrium),5)
r1,K1=equilibrium(1.,u,p)
println("Potential: assembly, solve")
r2,K2=pot(1.,u,p)
@show norm(r1.a-r2.a)/norm(r1.a) norm(K1.A-K2.A)/norm(K1.A) Base.summarysize(K1.A) Base.summarysize(K2.A)
timing(()->pot(1.,u,p),11)
b=runmodel(pot)
@show [s.iterations for s in b.history] norm(u.a-b.solution[1].a)/norm(u.a)
timing(()->runmodel(pot),5)
