import numpy as np, glob, json
from mixlib import load, chain_stats
from analyze import rank_rhat
out={}
for tag in ('star','pr52'):
    d=load(tag); e=d['eloc']; lp=d['logpsi']; kg=e-d['kgrad']
    for b0 in (0,20,40,80,165):
        s=slice(b0*4,None)
        if e[:,s].shape[1] < 8: continue
        u=chain_stats(e[0::2,s]); c=chain_stats(e[1::2,s]); k=chain_stats(kg[:,s]); a=chain_stats(e[:,s])
        out[f'{tag}_from{b0}']=dict(E=[a[0],a[1]], start_gap=[u[0]-c[0],float(np.hypot(u[1],c[1]))], kgap=[k[0],k[1]], rank_rhat_log=rank_rhat(lp[:,s]), uniform=[u[0],u[1]], compressed=[c[0],c[1]])
for b0 in (0,20,40,80):
    a=out[f'star_from{b0}']; b=out[f'pr52_from{b0}']
    out[f'direct_gain_from{b0}']=[b['E'][0]-a['E'][0], float(np.hypot(a['E'][1],b['E'][1]))]
    for nm in ('uniform','compressed'):
        out[f'direct_gain_{nm}_from{b0}']=[b[nm][0]-a[nm][0], float(np.hypot(a[nm][1],b[nm][1]))]
print(json.dumps(out,indent=1)); json.dump(out,open('tail_checks.json','w'),indent=1)
