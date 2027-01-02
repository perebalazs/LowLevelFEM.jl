BLAS.set_num_threads(1)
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
    let b=b, c=c, bs=bs, cs=cs
    W = skew(p)
    R = I + a*W + b*(W*W)
    J = I - b*W + c*(W*W)
    # A J(p)v vektor p szerinti első deriváltja, rögzített v mellett
    H(v) = b*skew(v) - c*(skew(W*v) + W*skew(v)) +
           2*(-bs*(W*v) + cs*(W*(W*v)))*p'
    R,J,H
    end
end
const G0=200000/2.6
const h0=2.5
const C0=(200000/.91)*(@SMatrix [1 .3 0;.3 1 0;0 0 .35])
const B0=@SMatrix [1. 0.;0. 1.;0. 0.]
function law(F,p,L,::Val{shear},::Val{energy}) where {shear,energy}
 R,J,H=rotation(p)
 A=R'*F
 if shear
  g=SVector(A[3,1],A[3,2])
  V=5/6*h0*G0*g
  energy && return dot(g,V)/2
  P=@SMatrix [0 0;0 0;V[1] V[2]]
  m=J'*(cross(P[:,1],A[:,1])+cross(P[:,2],A[:,2]))
  return R*P,m,zero(F)
 end
 K=J*L
 e=SVector(A[1,1]-1,A[2,2]-1,A[1,2]+A[2,1])
 k=SVector(K[2,1],-K[1,2],K[2,2]-K[1,1])
 d=(A[1,2]-A[2,1])/2
 N=h0*C0*e
 M=h0^3/12*C0*k
 D=.1*h0*G0*d
 energy && return (dot(e,N)+dot(k,M)+D*d)/2
 P=@SMatrix [N[1] N[3]+D/2;N[3]-D/2 N[2];0 0]
 Z=@SMatrix [-M[3] -M[2];M[1] M[3];0 0]
 m=J'*(cross(P[:,1],A[:,1])+cross(P[:,2],A[:,2]))+H(L[:,1])'*Z[:,1]+H(L[:,2])'*Z[:,2]
 R*P,m,J'*Z
end
function bench(fun,f)
 function solve()
  x=zeros(length(f)); hist=Int[]
  for l in (.25,.625,1.)
   tol=0.
   for i in 0:20
    r,K=fun(x)
    b=l*f-r
    i==0 && (tol=max(1e-7,1e-8*norm(b)))
    if norm(b)<tol
     push!(hist,i);break
    end
    i==20 && error("Newton")
    x+=K\b
   end
  end
  x,hist
 end
 x,hist=solve()
 @show hist dot(f,x)/(-200)
 @assert isapprox(dot(f,x)/(-200),-22.941198948267857;rtol=1e-8)
 flush(stdout)
 for (g,n) in ((()->fun(x),11),(solve,5))
  g();GC.gc()
  ts=map(1:n) do _
   t=@timed g()
   (1000t.time,t.bytes/2^20)
  end
  println(sort(ts)[n÷2+1]," range ",extrema(first,ts));flush(stdout)
 end
 x
end
