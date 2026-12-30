"""Untrimmed chain-ratio estimates. Retain full-chain sufficient statistics."""
from pathlib import Path
import sys,json
import numpy as np

def review(n,keys):
    model=json.load(open(f'fit{n}.json'))
    co=model['coefficients']
    names=list(co)
    mat=np.array(list(co.values())).T
    before,err={96:(-.49718378,.0000282),108:(-.49098467,.0000303)}[n]
    stats=[]
    results=[]
    for key in keys:
        raw=np.load(key+str(n)+'.npz')
        meta=json.loads(str(raw['meta']))
        xy=raw['xy']
        x,y=xy[:,:,:25]@mat,xy[:,:,25:50]@mat
        a,b,c=x*x,x*y,y*y
        # Sufficient statistics include time splits within each chain.
        group=np.stack([a,b,c],axis=-1).reshape(len(x),2,x.shape[1]//2,len(names),3).sum(2)
        report=summarize(group.sum(1),names,n,before,err)
        details={}
        for j,k in enumerate(names):
            E=report['energy'][k]['value']*n
            IF=(b[:,:,j]-E*a[:,:,j]).ravel()
            v=np.sort(abs(IF))[::-1]
            w=a[:,:,j].ravel()
            h=[1./np.log(v[:r]/v[r]).mean() for r in [int(len(v)**.5),len(v)//100]]
            H=group[:,:,:,0:2][:,:,j]
            half=(H[:,:,1]-E*H[:,:,0])/(H[:,:,0].mean()*n)
            td=half[:,0]-half[:,1]
            sd=half.mean(1)
            split=sd[:len(sd)//2]-sd[len(sd)//2:]
            details[k]=dict(hill=h,max_squared_share=v[0]**2/(v@v),weight_fraction=w.mean()**2/(w*w).mean(),
                z_time=td.mean()/td.std(ddof=1)*len(td)**.5,z_start=split.mean()/split.std(ddof=1)*len(split)**.5,
                worst_row=int(np.argmax(abs(IF))))
        report.update(meta=meta,diagnostics=details,acceptance=raw['stat'].tolist())
        results.append(report)
        stats.append(group)
    both=summarize(np.concatenate(stats).sum(1),names,n,before,err)
    out=dict(names=names,stages=results,pooled=both,reference=[before,err])
    for k in names:
        a=both['energy'][k]
        d=both['paired'][k+'-parent']
        print(n,k,'%.8f (%.1f) d %.2f (%.2f) var %.6f'%(a['value'],a['se']*1e6,d['value']*1e6,d['se']*1e6,both['variance'][k]['value']))
    for k in ['retain-reset','retain-global','extended-retain','extvar-extended','variance-retain']:
        p=both['paired'][k]
        print(k,round(1e6*p['value'],2),round(p['se']*1e6,2))
    for r in results:
        print(r['meta']['seed'],r['diagnostics']['extended'])
    if keys==['test1-','test2-']:
        json.dump(out,open(f'result{n}.json','w'),indent=1)
        # Float64 NPZ, axes seed x chain x time half x model x (X²,XY,Y²).
        np.savez_compressed(f'chains{n}.npz',sums=np.stack(stats),names=names)
    return out

def summarize(sums,names,n,before,err):
    def estimates(s):
        a,b,c=s.T
        e=b/a
        return e/n,(c/a-e*e)/n
    total=sums.sum(0)
    def batch(x):
        return np.array([estimates(z) for z in x])
    est=np.array(estimates(total))
    delete=batch(total-sums)
    per=batch(sums)
    def se(x):
        return np.sqrt(len(x)-1)*x.std()
    def item(which,i,j=None):
        def contrast(z):
            return z[...,which,i] + 0. if j is None else z[...,which,i]-z[...,which,j]
        v,d,s=contrast(est),contrast(delete),contrast(per)
        return dict(value=v,se=se(d),omit_min=d.min(),omit_max=d.max(),
                    chains_negative=int((s<0).sum()),chains=len(s))
    pairs=[(k,'parent') for k in names]
    pairs+=[('global','linked'),('retain','reset'),('retain','first'),('retain','global'),
            ('half','global'),('retain','full'),('extended','retain'),('extended','global'),
            ('extvar','extended'),('anchored','extended'),('variance','retain')]
    out={}
    for i,(name,contrast) in enumerate([('energy','paired'),('variance','variance_paired')]):
        out[name]={k:item(i,j) for j,k in enumerate(names)}
        out[contrast]={a+'-'+b:item(i,names.index(a),names.index(b)) for a,b in pairs}
    out['queue']={k:dict(value=e['value']-before,nominal_se=np.hypot(e['se'],err)) for k,e in out['energy'].items()}
    return out

if __name__=='__main__':
    for k in sys.argv[1:]:
        paths=[p for p in ['test1-','test2-'] if Path(p+k+'.npz').exists()]
        if paths:review(int(k),paths)
