"""Coupled run released one period later (lf2ref1) against the matched reference; run from a folder holding grade_loop_allsites.py and loop_allsites_k4.csv."""
import csv, sys, numpy as np
sys.path.insert(0,'.')
import grade_loop_allsites as g
from scripts import replay_gate as rg, replay_lf as lf
Q = list(g.QOIS)
k4 = {(float(r['rpm']),float(r['theta'])):r for r in csv.DictReader(open('loop_allsites_k4.csv'))}
rows=[]
for rpm,th in lf.conditions():
    try:
        a = g.qois(rg.run_dir(f'lf2ref1_l8_rpm{rpm:g}_th{th:g}'))
        b = g.qois(rg.run_dir(f'lf2ref_l8_rpm{rpm:g}_th{th:g}'))
    except (FileNotFoundError, ValueError) as e:
        print(rpm,th,'FAILED',e); continue
    r={'rpm':rpm,'theta':th}
    for q in Q:
        r['ref_'+q], r['shift_'+q] = b[q], a[q]; r['diff_'+q] = 100*(a[q]/b[q]-1)
    rows.append(r)
print('sites',len(rows))
ok = lambda x: np.isfinite(x) and abs(x)<=5
for q in Q:
    d=np.array([r['diff_'+q] for r in rows]); d=np.abs(d[np.isfinite(d)])
    e=[float(k4[(r['rpm'],r['theta'])]['err_'+q]) for r in rows]
    fail=[r for r,x in zip(rows,e) if np.isfinite(x) and abs(x)>5]
    print(f"{q:11s} coupled repeat within 5 %: {np.sum(d<=5)}/{len(d)} median {np.median(d):.1f} max {d.max():.1f} | K4 fails {len(fail)}, of which coupled also moves >5 %: {sum(not ok(r['diff_'+q]) for r in fail)}")
print('coupled repeat, all four within 5 %:', sum(all(ok(r['diff_'+q]) for q in Q) for r in rows))
with open('coupled_release_shift_l8.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
