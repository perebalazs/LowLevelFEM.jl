"""Q9 shell benchmark for DOLFINx 0.10, one MPI rank. Set OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1. Times are median, min, max in ms after warm-up."""
import numpy as np, ufl as q, time
from mpi4py import MPI
from dolfinx import mesh,fem
from scipy.sparse.linalg import spsolve
clock=time.perf_counter
m=mesh.create_rectangle(MPI.COMM_SELF,[[0.,0.],[200.,80.]],[4,2],cell_type=mesh.CellType.quadrilateral)
V=fem.functionspace(m,("Lagrange",2,(6,)))
x=fem.Function(V)
v=q.TestFunction(V)
def split(w):
 return q.as_vector([w[i] for i in range(3)]),q.as_vector([w[i] for i in range(3,6)])
u,p=split(x)
du,dp=split(v)
def skew(w):
 i,j,k=w
 return q.as_matrix([[0,-k,j],[k,0,-i],[-j,i,0]])
s=q.dot(p,p)
small=q.lt(s,.01)
t=q.sqrt(q.max_value(s,.001))
def select(a,b):return q.conditional(small,a,b)
a=select(1-s/6+s**2/120-s**3/5040+s**4/362880,q.sin(t)/t)
b=select(.5-s/24+s**2/720-s**3/40320+s**4/3628800,2*(q.sin(t/2)/t)**2)
c=select(1/6-s/120+s**2/5040-s**3/362880+s**4/39916800,(1-a)/t**2)
W=skew(p)
R=q.Identity(3)+a*W+b*W*W
J=q.Identity(3)-b*W+c*W*W
F=q.as_matrix([[1,0],[0,1],[0,0]])+q.grad(u)
A=R.T*F
K=J*q.grad(p)
def strains(A,K):
 return q.as_vector([A[0,0],A[1,1],A[0,1]+A[1,0]]),q.as_vector([K[1,0],-K[0,1],K[1,1]-K[0,0]]),(A[0,1]-A[1,0])/2,q.as_vector([A[2,0],A[2,1]])
e,k,d,g=strains(A,K)
e=e-q.as_vector([1,1,0])
h=2.5
G=200000/2.6
C=200000/.91*q.as_matrix([[1,.3,0],[.3,1,0],[0,0,.35]])
N=h*C*e
M=h**3/12*C*k
D=.1*h*G*d
S=5/6*h*G*g
# 3x3 membrane, bending and drilling. 2x2 transverse shear.
full=q.dx(degree=5)
red=q.dx(degree=3)
E=.5*(q.dot(N,e)+q.dot(M,k)+D*d)*full+.5*q.dot(S,g)*red
edges=mesh.locate_entities_boundary(m,1,lambda y:np.isclose(y[0],200))
tags=mesh.meshtags(m,1,edges,np.ones(len(edges),dtype=np.int32))
ds=q.Measure('ds',domain=m,subdomain_data=tags)(1)
f=fem.assemble_vector(fem.form(-2.5*du[2]*ds)).array.copy()
fixed=fem.locate_dofs_geometrical(V,lambda y:np.isclose(y[0],0))
bc=fem.dirichletbc(np.zeros(6),fixed,V)
kernels=[]
def bench(r):
 start=clock()
 opts=dict(jit_options={'timeout':300,'cffi_extra_compile_args':['-O2']})
 rf=fem.form(r,**opts)
 jf=fem.form(q.derivative(r,x),**opts)
 print('form setup (s)',clock()-start)
 def assemble():
  y=fem.assemble_vector(rf).array.copy()
  B=fem.assemble_matrix(jf,bcs=[bc])
  return y,B.to_scipy()
 def solve():
  x.x.array[:]=0
  hist=[]
  for l in [.25,.625,1.]:
   for i in range(20):
    y,B=assemble()
    z=l*f-y
    z.reshape(-1,6)[fixed]=0
    err=np.linalg.norm(z)
    if i==0:tol=max(1e-7,1e-8*err)
    if err<tol:break
    x.x.array[:]+=spsolve(B.tocsr(),z)
   else:raise ValueError(err)
   hist.append(i)
  return hist
 print(solve(),x.x.array@f/(-200))
 for fun,n in [(assemble,11),(solve,5)]:
  times=[]
  for _ in range(n):
   t0=clock()
   fun()
   times.append((clock()-t0)*1000)
  print(fun.__name__,np.median(times),min(times),max(times))
 kernels.append((assemble,solve))
 return x.x.array.copy()
print('potential')
xp=bench(q.derivative(E,x,v))
print('weak')
# Explicit first variation of the right Jacobian and rotated surface gradient.
bs=select(-1/24+s/360-s**2/13440+s**3/907200,(a/2-b)/t**2)
cs=select(-1/120+s/2520-s**2/120960+s**3/9979200,(b-3*c)/(2*t**2))
dW=skew(dp)
dJ=-b*dW+c*(dW*W+W*dW)+2*q.dot(p,dp)*(-bs*W+cs*W*W)
dA=R.T*q.grad(du)-skew(J*dp)*A
dK=dJ*q.grad(p)+J*q.grad(dp)
de,dk,dd,dg=strains(dA,dK)
xw=bench((q.dot(N,de)+q.dot(M,dk)+D*dd)*full+q.dot(S,dg)*red)
print('rel',np.linalg.norm(xp-xw)/np.linalg.norm(xp))

# Alternate order to limit bias from CPU frequency changes.
for j, count in enumerate([40, 10]):
    samples = np.zeros((count, 2))
    for i in range(count):
        for method in (i % 2, 1 - i % 2):
            fun = kernels[method][j]
            start = clock()
            fun()
            samples[i, method] = 1000 * (clock() - start)
    print("Paired", fun.__name__, "ms (potential, weak)", np.median(samples, axis=0),
          "median ratio", np.median(samples[:,0] / samples[:,1]))
