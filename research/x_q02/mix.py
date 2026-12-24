import numpy as np, glob, json
from mixlib import load, rhat, rank_rhat, chain_stats
out = {}
for tag in ('star', 'pr52'):
    d = load(tag); e = d['eloc']; lp = d['logpsi']; nb = d['nb']
    rows = []
    for b0 in (0, 10, 20, 30, 40, 60, 80, 100):
        if nb - b0 < 8: continue
        ee = e[:, b0*4:]; ll = lp[:, b0*4:]
        u = chain_stats(ee[0::2]); c = chain_stats(ee[1::2])
        E, se = chain_stats(ee)
        rows.append(dict(drop=b0, blocks=nb-b0, E=round(E,2), se=round(se,2), rhat_E=round(rhat(ee),4), rank_rhat_log=round(rank_rhat(ll),4),
            start_gap=round(u[0]-c[0],2), start_gap_se=round(float(np.hypot(u[1],c[1])),2),
            logstart_gap=round(float(ll[0::2].mean()-ll[1::2].mean()),3)))
    # per-block-window means by start
    win = []
    for a in range(0, nb, 20):
        ee = e[:, a*4:(a+20)*4]
        win.append((a, round(float(ee[0::2].mean()),1), round(float(ee[1::2].mean()),1), round(float(lp[:, a*4:(a+20)*4][0::2].mean()-lp[:, a*4:(a+20)*4][1::2].mean()),3)))
    out[tag] = dict(rows=rows, windows_uniform_compressed_loggap=win)
print(json.dumps(out, indent=1))
