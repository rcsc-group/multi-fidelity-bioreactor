"""kLa fitted over 1, 3 and 5 rocking periods: coupled release shift, 1-period replay (lf2rst) and 4-period replay (lf2k4) against lf2ref."""
import json, sys, numpy as np
sys.path.insert(0,'.')
from scripts import postprocess as pp, replay_gate as rg, replay_lf as lf
TH={'kLa10':0.10,'kLa25':0.25,'kLa50':0.50}
def series(rid):
    run=rg.run_dir(rid); p=json.loads((run/'params.json').read_text())
    t_bio,T=pp._t_scales(p); t,c=pp._compute_c_star(run)
    return t,c,T,t_bio
data={}
for rpm,th in lf.conditions():
    s=f'_l8_rpm{rpm:g}_th{th:g}'
    data[(rpm,th)]={k:series('lf2'+k+s) for k in ('ref','ref1','rst','k4')}
for n in (1,3,5):
    print(f'--- fit window {n} period(s)')
    val={key:{k:{q:pp._kla_period_at_threshold(v[0],v[1],x,v[2],n) for q,x in TH.items()} for k,v in d.items()} for key,d in data.items()}
    for k,name in (('ref1','coupled, release +1 period'),('rst','replay 1 period'),('k4','replay 4 periods')):
        out=[]; allok=np.ones(len(val),bool)
        for q in TH:
            e=np.array([100*(v[k][q]/v['ref'][q]-1) for v in val.values()])
            f=np.isfinite(e); a=np.abs(e[f]); out.append(f'{q} {np.sum(a<=5)}/{f.sum()} med {np.median(a):.1f}')
            allok&=np.where(f,np.abs(e)<=5,False)
        print(f'{name:28s}', ' | '.join(out), '| all three kLa', allok.sum())
