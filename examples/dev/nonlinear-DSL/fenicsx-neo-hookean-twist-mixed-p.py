#!/usr/bin/env python3
"""LLFEM mixed csavarási példa FEniCSx-ben (DOLFINx 0.10).

Futtatás a Debian rendszer Pythonjával:
    /usr/bin/python3 fenicsx-neo-hookean-twist-mixed-p.py [n]
Alapérték: n=2, Q2/Q1, 80 hexaéder, 3189 szabad ismeretlen.
Egy folyamat, egy szál, direkt UMFPACK; nincs Gmsh vagy kézi feszültségtörvény.
Az első JIT-fordítás/összeállítás külön szerepel; két előmelegítő korrekció
után a teljes, nulláról induló Newton-futást mérjük. A futás JSON-t is ment.
Meglévő JIT-gyorsítótár esetén az első szakasz is rövidebb lehet.

API: https://docs.fenicsproject.org/dolfinx/v0.10.0.post5/python/generated/dolfinx.fem.petsc.html
Mixed UFL: https://docs.fenicsproject.org/dolfinx/v0.10.0.post5/python/demos/demo_cahn-hilliard.html
"""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import json
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import ufl
from basix.ufl import element, mixed_element
from mpi4py import MPI
from petsc4py import PETSc
import dolfinx
from dolfinx import fem, geometry, mesh
from dolfinx.fem import petsc

assert MPI.COMM_WORLD.size == 1, "Ez a rövid összehasonlítás egy MPI-folyamathoz készült."
assert np.issubdtype(PETSc.ScalarType, np.floating), "Valós PETSc-telepítés szükséges."
n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
assert n > 0
domain = mesh.create_box(MPI.COMM_WORLD, [[0., 0., 0.], [10., 1., 1.]],
                         [10*n, n, n], cell_type=mesh.CellType.hexahedron)
cell = domain.basix_cell()
W = fem.functionspace(domain, mixed_element([
    element("Lagrange", cell, 2, shape=(3,)), element("Lagrange", cell, 1)]))
Vu, _ = W.sub(0).collapse()
zero = fem.Function(Vu)
left = mesh.locate_entities_boundary(domain, 2, lambda x: np.isclose(x[0], 0.))
bc = fem.dirichletbc(zero, fem.locate_dofs_topological((W.sub(0), Vu), 2, left), W.sub(0))
right = mesh.locate_entities_boundary(domain, 2, lambda x: np.isclose(x[0], 10.))
tags = mesh.meshtags(domain, 2, np.sort(right), np.ones(len(right), dtype=np.int32))
dx = ufl.Measure("dx", domain=domain, metadata={"quadrature_degree": 5})
ds = ufl.Measure("ds", domain=domain, subdomain_data=tags, metadata={"quadrature_degree": 5})

# Szabadenergia és követőterhelés: pontosan az LLFEM-példa összefüggései.
E, nu = 200., .49
mu, kappa = E/(2*(1+nu)), E/(3*(1-2*nu))
w = fem.Function(W)
u, p = ufl.split(w)
v, q = ufl.TestFunctions(W)
F = ufl.Identity(3) + ufl.grad(u)
J = ufl.det(F)
psi = mu/2*(ufl.inner(F, F)/J**(2/3)-3) + p*ufl.ln(J) - p**2/(2*kappa)
X = ufl.SpatialCoordinate(domain)
t0 = ufl.as_vector((0., -30*(X[2]-.5), 30*(X[1]-.5)))
load = fem.Constant(domain, PETSc.ScalarType(0.))
external = ufl.dot(v, F*t0)*ds(1)  # Referenciafelületen integrált F*t0.
R = ufl.derivative(psi*dx, w, ufl.TestFunction(W)) - load*external
Jac = ufl.derivative(R, w, ufl.TrialFunction(W))

# JIT-fordítás és első összeállítás; a tömböket később újra felhasználjuk.
print(f"DOLFINx {dolfinx.__version__}; n={n}, Q2/Q1; első fordítás...", flush=True)
started = perf_counter()
Rf, Jf, ff = fem.form([R, Jac, external])
A, r, f = petsc.create_matrix(Jf), petsc.create_vector(W), petsc.create_vector(W)
dw = w.x.petsc_vec.duplicate()


def assemble():
    """K, reziduum és a relatív norma terhelési skálája, az aktuális w-ből."""
    began = perf_counter()
    A.zeroEntries()
    petsc.assemble_matrix(A, Jf, bcs=[bc])
    A.assemble()
    for vector, form in ((r, Rf), (f, ff)):
        with vector.localForm() as local:
            local.set(0.)
        petsc.assemble_vector(vector, form)
        vector.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
    # Homogén befogás; w és dw itt mindig nulla, ezért nincs külön lifting.
    petsc.set_bc(r, [bc])
    return perf_counter()-began


assemble()
first_build_seconds = perf_counter()-started
assert r.norm() < 1e-10
solver = PETSc.KSP().create(domain.comm)
solver.setType("preonly")
solver.getPC().setType("lu")
solver.getPC().setFactorSolverType("umfpack")  # LLFEM: szintén SuiteSparse/UMFPACK.
solver.setErrorIfNotConverged(True)
started = perf_counter()
load.value = .01
for _ in range(2):
    assemble()
    solver.setOperators(A)
    solver.solve(r, dw)
    w.x.petsc_vec.axpy(-1., dw)
    w.x.scatter_forward()
warmup_seconds = perf_counter()-started
w.x.array[:] = 0.
w.x.scatter_forward()

# Adaptív teherlépések, teljes Newton: K*dw = -R.
loadSteps, maxiter, tol = 100, 20, 1e-7
dl_min, dl_max = 1e-4, 2./loadSteps
lam, dl, rejected = 0., 1./loadSteps, 0
loads, states, iterations, residuals = [0.], [w.x.array.copy()], [], []
assembly_seconds = linear_seconds = 0.
started = perf_counter()
while lam < 1.:
    trial = min(lam+dl, 1.)
    load.value = trial
    old, converged = w.x.array.copy(), False
    print(f"{len(loads)}: {100*trial:.2f}%-(", end="", flush=True)
    for j in range(maxiter+1):
        assembly_seconds += assemble()
        err = r.norm()/max(trial*f.norm(), 1e-12)
        if not np.isfinite(err):  # Pl. J<=0: elutasítás és kisebb teherlépés.
            break
        if err < tol:
            converged = True
            iterations.append(j)
            residuals.append(err)
            break
        if j == maxiter:
            break
        print(("," if j else "")+str(j+1), end="", flush=True)
        began = perf_counter()
        solver.setOperators(A)
        solver.solve(r, dw)
        linear_seconds += perf_counter()-began
        w.x.petsc_vec.axpy(-1., dw)
        w.x.scatter_forward()
    if converged:
        lam = trial
        loads.append(lam)
        states.append(w.x.array.copy())
        dl = min(1.1*dl, dl_max)
        print(")✓", flush=True)
    else:
        w.x.array[:] = old
        w.x.scatter_forward()
        rejected += 1
        print(")↯", flush=True)
        if dl <= dl_min:
            raise RuntimeError("Nincs konvergencia a minimális terheléslépéssel.")
        dl = max(dl/1.3, dl_min)
newton_seconds = perf_counter()-started

# Gyors fizikai ellenőrzés és a mérési adatok mentése (a mért időn kívül).
uh, ph = w.sub(0).collapse(), w.sub(1).collapse()
point = np.array([[10., 1., 1.]])
tree = geometry.bb_tree(domain, 3)
hits = geometry.compute_colliding_cells(domain, geometry.compute_collisions_points(tree, point), point)
tip = uh.eval(point, np.array([hits.links(0)[0]], dtype=np.int32)).reshape(-1)
summary = dict(dolfinx=dolfinx.__version__, n=n, order=2, cells=10*n**3,
    free_dofs=W.dofmap.index_map.size_global-len(bc.dof_indices()[0]),
    threads=1, mpi_processes=1, solver="UMFPACK", quadrature_degree=5,
    first_form_build_and_assembly_seconds=first_build_seconds, warmup_seconds=warmup_seconds,
    newton_seconds=newton_seconds, assembly_seconds=assembly_seconds,
    linear_seconds=linear_seconds, accepted_steps=len(iterations), rejected_steps=rejected,
    newton_corrections=sum(iterations), max_relative_residual=max(residuals),
    tip_corner_displacement=tip.tolist(), pressure_range=[float(ph.x.array.min()), float(ph.x.array.max())])
assert loads[-1] == 1. and max(residuals) < tol
print(json.dumps(summary, indent=2))
Path(f"fenicsx-twist-n{n}-timing.json").write_text(json.dumps(summary, indent=2)+"\n")
for obj in (solver, dw, f, r, A):
    obj.destroy()
