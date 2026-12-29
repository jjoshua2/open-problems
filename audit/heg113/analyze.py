"""Summarize *own* complete series with chain errors and selected upstream diagnostics."""
import hashlib
import json
import sys

import numpy as np
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate


def by_chain(a):
    x = a.mean(axis=1)
    return dict(mean=float(x.mean()),se=float(x.std(ddof=1)/np.sqrt(len(x))),
                halves=[float(z.mean()) for z in np.split(a,2,axis=1)],
                low=float(a.min()),high=float(a.max()),rhat=stats.rhat(a)['rhat'])


def one(path,seed,start):
    with np.load(path,allow_pickle=False) as r:
        assert r['seed']==seed and str(r['start'])==start
        d = r['rows']
        if d.shape!=(512,7,128) or not np.isfinite(d).all():
            raise ValueError('Need 512 completed measurements for every chain')
        e,l,tl,tg,order,drift,plain = d.transpose(1,2,0)
        diag = stats.diagnose(e,l).to_dict()
        k = kinetic_estimators_gate(tl,tg)
        windows = []
        for j in range(0,e.shape[1],64):
            windows.append([float(q[:,j:j+64].mean()) for q in (e,tl-tg,order,l)])
        assert (drift==drift[0]).all() and (plain==plain[0]).all()
        # Sensitivity only. No row or chain is removed from the reported mean.
        med = np.median(l,axis=1)
        high = med>=np.median(med)+1.
        flat = np.sort(e.ravel())
        sensitivity = dict(high_chains=int(sum(high)),highest_chain_mean=float(e.mean(1).max()),
             lowest_chain_mean=float(e.mean(1).min()),
             high_group=float(e[high].mean()) if high.any() else None,
             remaining_group=float(e[~high].mean()),median=float(np.median(e)),
             median_chain=float(np.median(e.mean(1))),
             omit_lowest_percent=float(flat[int(np.ceil(0.01*flat.size)):].mean()),
             max_delete_one_shift=float(abs(e.mean(1)-e.mean()).max()/(len(e)-1)))
        return dict(seed=int(seed),start=start,samples=int(e.size),chains=len(e),seconds=float(r['seconds']),
                    tau=float(r['tau']),warmup=r['warm'].tolist(),
                    sha256_rows=hashlib.sha256(d.astype('<f8').tobytes()).hexdigest(),
                    energy=by_chain(e),kinetic_gap=by_chain(tl-tg),order=by_chain(order),
                    logabs=by_chain(l),windows=windows,
                    acceptance=dict(drift=float(drift.mean()),plain=float(plain.mean())),
                    per_chain=np.stack([a.mean(axis=1) for a in (e,tl-tg,order,l)],axis=-1).tolist(),
                    sensitivity=sensitivity,upstream_stats=diag,kinetic_estimators=k)


def report(first,second):
    runs=[one(first,7511301,'ordered'),one(second,7511302,'uniform')]
    def compare(key):
        a,b = (r[key] for r in runs)
        return abs(a['mean']-b['mean'])/np.hypot(a['se'],b['se'])
    mean = np.mean([r['energy']['mean'] for r in runs])
    se = np.hypot(*(r['energy']['se'] for r in runs))/2
    controls={}
    for name,m,s in [('listed',-13424.5,0.5),('pr182',-13444.004,0.722)]:
        controls[name]=dict(gain=m-mean,combined_se=np.hypot(se,s),z=(m-mean)/np.hypot(se,s))
    return dict(evidence='own sampling',units='microHa/e',runs=runs,
                starts_z={k:compare(k) for k in ('energy','kinetic_gap','order','logabs')},
                mean=mean,se=se,samples=sum(r['samples'] for r in runs),controls=controls)


if __name__=='__main__':
    print(json.dumps(report(*sys.argv[1:]),indent=2,allow_nan=False,default=float))
