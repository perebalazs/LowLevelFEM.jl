import csv
import json
from pathlib import Path
import re
root=Path(__file__).parent
rows=list(csv.DictReader((root/'julia-timing.tsv').open(),delimiter='\t'))
f=json.loads((root/'fenicsx/fenicsx-twist-n3-timing.json').read_text())
loads=json.loads((root/'fenicsx/loads.json').read_text())
reference=list(csv.DictReader((root/'loads.tsv').open(),delimiter='\t'))
assert f['free_dofs']==9316 and f['cells']==270 and f['n']==3
assert f['threads']==f['mpi_processes']==1 and f['quadrature_degree']==5
assert f['accepted_steps']==len(reference) and f['max_relative_residual']<1e-7
assert [int(r['corrections']) for r in reference]==loads['iterations']
assert max(abs(float(r['load'])-l) for r,l in zip(reference,loads['loads'][1:]))<1e-14
rows.append(dict(implementation='FEniCSx',version=f['dolfinx'],newton_seconds=f['newton_seconds'],
    assembly_seconds=f['assembly_seconds'],linear_stage_seconds=f['linear_seconds'],extra_seconds=0,
    first_assembly_seconds=f['first_form_build_and_assembly_seconds'],warmup_seconds=f['warmup_seconds'],
    steps=f['accepted_steps'],corrections=f['newton_corrections'],rejected=f['rejected_steps'],max_residual=f['max_relative_residual']))
folder={'LLFEM':'llfem','Gridap':'gridap','Ferrite':'ferrite','FEniCSx':'fenicsx'}
for row in rows:
    memory=(root/folder[row['implementation']]/'memory.txt').read_text()
    row['peak_rss_MiB']=int(re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)',memory)[1])/1024
    row['process_wall_time']=re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)',memory)[1]
    assert re.search(r'Exit status:\s*0',memory)
    row.update(n=3,order=2,cells=270,free_dofs=9316,threads=1)
with (root/'timing-memory.csv').open('w',newline='') as target:
    writer=csv.DictWriter(target,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
errors=list(csv.DictReader((root/'field-errors.tsv').open(),delimiter='\t'))
lines=['Nagyobb mixed csavarási próba – 2026. december 3.','',
'270 hexaéder, Q2/Q1, 9316 szabad ismeretlen, n=3. A korábbi n=2 próba 80 elemet és 3189 szabad ismeretlent használt.',
'Egy Julia-/BLAS-szál, FEniCSx esetében egy MPI-folyamat. Direkt lineáris megoldás. A négy program egymás után futott.',
'Azonos Neo-Hooke mixed szabadenergia, F*t0 követőteher és annak deriváltja, 27/9 Gauss-pont elemenként/felületenként.',
'Két előmelegítő korrekció után nulláról kezdődik a teljes Newton-idő. A csomagimport, háló/terek felépítése, első összeállítás és a végső pontkiértékelés ezen az időn kívül történik.',
'A csúcsmemória a teljes folyamat legnagyobb rezidens memóriája /usr/bin/time -v szerint, MiB-ban. Tartalmazza a környezetet, a JIT-fordítást és az eredménykiértékelést is. A Julia allokált bájtjai és a csúcsmemória különböző mérőszámok.',
'A memória az itt használt futtatható kódokra vonatkozik. Gridap és FEniCSx minden elfogadott állapotot megőriz, az LLFEM és Ferrite mérőkódja csak az aktuális állapotot és a konvergenciatörténetet őrzi.',
'Az LLFEM geometriai cache-t használ és megtartja a prepare_multifield_system/solveField menetét. Ferrite közös lokális energiahessianból állítja össze a mixed blokkokat, és a bal oldali szabad ismeretleneket koordináta szerint választja ki. Gridap :local móddal fut. FEniCSx UFL/FFCx energiaderiválást és UMFPACK-ot használ.',
'A részidők kissé eltérő munkát tartalmaznak. LLFEM lineáris idejében a solveField előkészítése is szerepel, Gridap külön méri a külső skálát, FEniCSx a skálát az összeállítási időbe számítja.', '',
'Program | Előmelegített Newton [s] | Összeállítás [s] | Teljes folyamat csúcsmemóriája [MiB]']
for r in rows:
    lines.append(f"{r['implementation']} {r['version']} | {float(r['newton_seconds']):.2f} | {float(r['assembly_seconds']):.2f} | {r['peak_rss_MiB']:.1f}")
lines+=['',f"Minden program {f['accepted_steps']} elfogadott teherlépést és {f['newton_corrections']} korrekciót végzett, {f['rejected_steps']} visszalépéssel. A terhelési út és a korrekciószám minden lépésben egyezik.",
'A végső mezők összevetése 45 belső pontban']
for e in errors:
    lines.append(f"{e['pair']}: max elmozduláseltérés {float(e['max_displacement_norm_difference']):.3g}, max nyomáseltérés {float(e['max_pressure_difference']):.3g}")
lines+=['','A teljes futássorozat 55 perces időkorláttal indult. A futások egyszeri mérések, a háttérterhelés és az órajel eltérései befolyásolhatják őket.']
text='\n'.join(lines)+'\n';(root/'comparison.txt').write_text(text);print(text)
