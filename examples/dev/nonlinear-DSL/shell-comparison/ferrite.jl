using Ferrite, LinearAlgebra, SparseArrays, StaticArrays, ForwardDiff
include("common.jl")
# Optional padding reproduces 21/12 AD inputs while keeping the same mechanics.
const wide = "--wide" in ARGS
const stride3 = wide ? 9 : 6
function setup()
 grid=generate_grid(Quadrilateral,(4,2),Vec((0.,0.)),Vec((200.,80.)))
 ip=Lagrange{RefQuadrilateral,2}()
 dh=DofHandler(grid)
 add!(dh,:u,ip)
 close!(dh)
 x=zeros(ndofs(dh));y=similar(x)
 apply_analytical!(x,dh,:u,v->v[1])
 apply_analytical!(y,dh,:u,v->v[2])
 free=findall(>(0),repeat(x,inner=6))
 f=zeros(6length(x))
 for i in eachindex(x)
  if x[i]≈200
   f[6i-3]=-200/12*(y[i]≈40 ? 2 : (y[i]≈0 || y[i]≈80) ? 1 : 4)
  end
 end
 geometry=Lagrange{RefQuadrilateral,1}()^2
 function rule(order)
  cv=CellValues(QuadratureRule{RefQuadrilateral}(order),ip,geometry)
  map(CellIterator(dh)) do cell
   reinit!(cv,cell)
   dofs=[6i-6+j for i in celldofs(cell) for j=1:6]
   pts=map(1:getnquadpoints(cv)) do q
    B=zeros(order==3 ? 2stride3+3 : stride3+3,54)
    for i=1:9,j=1:3
     d=6i-6+j
     B[stride3+j,d+3]=shape_value(cv,q,i)
     for a=1:2
      k=3a-3+j
      B[k,d]=shape_gradient(cv,q,i)[a]
      order==3 && (B[k+stride3+3,d+3]=B[k,d])
     end
    end
    B,getdetJdV(cv,q)
   end
   dofs,pts
  end
 end
 mb,sh=rule(3),rule(2)
 K=kron(allocate_matrix(dh),ones(6,6))
 free,f[free],mb,sh,K
end
const free,loadvec,mb,sh,K0=setup()
@show pkgversion(Ferrite) length(free) sum(loadvec)
flush(stdout)
function response(z,s::Val{S},e::Val{E}) where {S,E}
 F=B0+SMatrix{3,2}(ntuple(i->z[i],6))
 p=SVector(z[stride3+1],z[stride3+2],z[stride3+3])
 L=S ? zero(F) : SMatrix{3,2}(ntuple(i->z[i+stride3+3],6))
 val=law(F,p,L,s,e)
 E && return val
 P,m,M=val
 if wide
  pad=zero(m)
  return S ? vcat(vec(P),pad,m) : vcat(vec(P),pad,m,vec(M),pad)
 end
 S ? vcat(vec(P),m) : vcat(vec(P),m,vec(M))
end
function part!(as,x,cells,s::Val{S},e::Val{E}) where {S,E}
 z=zeros(S ? stride3+3 : 2stride3+3)
 f=z->response(z,s,e)
 fd=ForwardDiff
 res=E ? fd.DiffResults.HessianResult(z) : fd.DiffResults.JacobianResult(z)
 cfg=E ? fd.HessianConfig(f,res,z) : fd.JacobianConfig(f,z)
 Ke=zeros(54,54); re=zeros(54); tmp=zeros(length(z),54)
 for (d,pts) in cells
  fill!(Ke,0);fill!(re,0);xe=x[d]
  for (B,w) in pts
   mul!(z,B,xe)
   if E
    fd.hessian!(res,f,z,cfg)
    r=fd.DiffResults.gradient(res)
    K=fd.DiffResults.hessian(res)
   else
    fd.jacobian!(res,f,z,cfg)
    r=fd.DiffResults.value(res)
    K=fd.DiffResults.jacobian(res)
   end
   mul!(re,B',r,w,1.)
   mul!(tmp,K,B)
   mul!(Ke,B',tmp,w,1.)
  end
  assemble!(as,d,Ke,re)
 end
end
function assemble(z,e)
 K=copy(K0); x=zeros(size(K,1));x[free]=z
 r=zero(x)
 a=start_assemble(K,r)
 part!(a,x,mb,Val(false),e)
 part!(a,x,sh,Val(true),e)
 r[free],K[free,free]
end
xw=bench(z->assemble(z,Val(false)),loadvec)
xp=bench(z->assemble(z,Val(true)),loadvec)
@show norm(xp-xw)/norm(xw)

