# SPDX-License-Identifier: Apache-2.0
"""Recompute contrasts in microhartrees/electron from per-chain sufficient series."""
import sys,json, numpy as np
def sem(x):return np.std(x,ddof=1)/np.sqrt(len(x))
def combine(rows):
    x,s=np.array(rows).T
    return [float(x.mean()),float(max(np.linalg.norm(s)/len(s),sem(x)))]
def stats(a,j=1):
    w=np.exp(a[...,0]-a[...,0].max())
    w/=w.mean()
    e=a[...,j]
    m=(w*e).mean()
    loo=((w*e).sum()-(w*e).sum(1))/(w.sum()-w.sum(1))
    return m,w*(e-m),loo,1/(w*w).mean()
def pair(a,b,j=1):
    m,z,loo,_=[x-y for x,y in zip(stats(a,j),stats(b,j))]
    se=max(sem(z.mean(1)),23*sem(loo),*(sem(z.reshape(-1,n).mean(1)) for n in [20,50,100,200]))
    return [float(m),float(se)]
def report(seeds,folder='cache',j=1):
    data=[dict(np.load(f'{folder}/v{s}.npz')) for s in seeds]
    names=list(data[0])
    print('seeds',seeds,'column',j)
    out={}
    for a,b in [(a,'joint') for a in names[1:]]+[('all','pair'),('charge','pair'),('spin','pair'),('all','charge'),('compact','pair'),('charge','compact')]:
        if a not in names or b not in names:continue
        raw=[pair(d[a],d[b],j) for d in data]
        agg=[combine(raw[:2]),combine(raw[2:])]
        total=combine(agg)
        out[a+'-'+b]=dict(raw=raw,by_base=agg,total=total,overlap=[stats(d[a],j)[3] for d in data])
        print(f'{a:8s} {b:8s}',np.array(raw)[:,0].round(3),np.array(total).round(3),round(min(out[a+'-'+b]['overlap']),3))
    return out
if __name__=='__main__':
    for group,seeds in [('valid',[975401,975402,975405,975406]),('test',[975431,975432,975435,975436])]:
        if group in sys.argv:
            out=report(seeds)
            if 'local' in sys.argv:
                out['local']=report(seeds,j=2)
            with open(group+'.json','w') as f:json.dump(out,f,indent=2)
