import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import runpy
import numpy as np
from pathlib import Path
import json

g=runpy.run_path('run.py',run_name='__main__')
points=np.array([(x,y,z) for x in (.25,2.3,5.1,7.7,9.8) for y in (.17,.53,.83) for z in (.19,.61,.89)])
geom,domain=g['geometry'],g['domain']
tree=geom.bb_tree(domain,3)
hits=geom.compute_colliding_cells(domain,geom.compute_collisions_points(tree,points),points)
assert all(len(hits.links(i)) for i in range(len(points)))
cells=np.array([hits.links(i)[0] for i in range(len(points))],dtype=np.int32)
u=g['uh'].eval(points,cells)
p=g['ph'].eval(points,cells).reshape(-1)
np.savetxt('samples.csv',np.column_stack((points,u,p)),delimiter=',',header='x,y,z,ux,uy,uz,p',comments='')
assert g['summary']['free_dofs']==9316
Path('loads.json').write_text(json.dumps(dict(loads=g['loads'],iterations=g['iterations'],residuals=g['residuals'])))
print('SAMPLES EXPORTED',flush=True)
