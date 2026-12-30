"""Second test of the three-step contrasts using frozen weights and new seeds."""
import json
import numpy as np
def confirm(n):
    obj=np.load(f'ablation{n}.npz')
    names=obj['names'].tolist()
    weights=obj['coefficients']
    meta,tot,tail=[],[],[]
    for i in [1,2]:
        a=np.load(f'confirm{i}-{n}.npz')
        meta.append(json.loads(str(a['meta'])))
        xy=a['xy']
        x,y=xy[:,:,:25]@weights,xy[:,:,25:50]@weights
        tot.append(np.stack([x*x,x*y,y*y],axis=-1).sum(1))
        f=x*y-x*x*((x*y).sum((0,1))/(x*x).sum((0,1)))
        shift=f[:,:,4]/(x[:,:,4]**2).mean()-f[:,:,5]/(x[:,:,5]**2).mean()
        v=np.sort(abs(shift).ravel())[::-1]
        t=len(v)
        z=shift[:,:shift.shape[1]//2].mean(1)-shift[:,shift.shape[1]//2:].mean(1)
        start=shift[:32].mean(1)-shift[32:].mean(1)
        tail.append(dict(hill=[1./np.log(v[:k]/v[k]).mean() for k in [int(t**.5),t//100]],
                 max_sq=v[0]**2/(v@v),z_half=z.mean()/z.std(ddof=1)*len(z)**.5,
                 z_start=start.mean()/start.std(ddof=1)*len(start)**.5))
    def calc(a):
        p=a.sum(0)
        def score(x):return x[...,1]/x[...,0]/n
        full,jk,bychain=score(p),score(p-a),score(a)
        out={}
        for i,j in [(4,5),(4,0),(4,2),(0,1),(2,3)]:
            delta=jk[:,i]-jk[:,j]
            out[names[i]+' minus '+names[j]]=dict(value=full[i]-full[j],se=delta.std()*(len(a)-1)**.5,
                low=delta.min(),high=delta.max(),favorable=int((bychain[:,i]<bychain[:,j]).sum()))
        return out
    np.savez_compressed(f'confirm{n}.npz',names=names,sums=tot)
    return dict(meta=meta,tail=tail,seeds=[calc(x) for x in tot],pooled=calc(np.concatenate(tot)))
out={n:confirm(n) for n in [96,108]}
json.dump(out,open('confirmation.json','w'),indent=1)
for n,data in out.items():
    print(n,data['tail'])
    for k,v in data['pooled'].items():print(n,k,round(1e6*v['value'],3),round(1e6*v['se'],3),v['favorable'])
