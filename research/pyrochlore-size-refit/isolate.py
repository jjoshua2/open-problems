"""Post-hoc ablation. Reuse each frozen split and change one coordinate family at a time."""
import json, time
from sample import load
from fit import solve
from assess import summarize
import numpy as np

def isolate(n):
    prev=json.load(open(f'fit{n}.json'))
    G=np.array(prev['coefficients']['global'])
    xy=np.load(f'train{n}.npz')['xy'].reshape(-1,52)
    x,y=xy[:,:25],xy[:,25:50]
    co={}
    for key,columns in [('bond',list(range(1,16))),('diag',[1,2,3]+list(range(16,25))),('combined',list(range(1,25)))]:
        for name,history in [('retain',True),('reset',False)]:
            c,t=solve(x,y,G,columns,ridge=.2,steps=3,recycle=history)
            co[key+'_'+name]=c
    np.testing.assert_allclose(co['combined_retain'],prev['coefficients']['extended'],rtol=1e-10,atol=1e-10)
    mat=np.column_stack(list(co.values()))
    sums=[]
    for s in [1,2]:
        xy=np.load(f'test{s}-{n}.npz')['xy']
        x,y=xy[:,:,:25]@mat,xy[:,:,25:50]@mat
        sums.append(np.stack([x*x,x*y,y*y],axis=-1).sum(1))
    def stats(a):
        def estimate(t):
            X,P,Q=t.T
            return P/X/n
        total=a.sum(0)
        vals=estimate(total)
        jk=np.array([estimate(t) for t in total-a])
        out={}
        for i,j in [(0,1),(2,3),(4,5),(4,0),(4,2),(2,0)]:
            diff=jk[:,i]-jk[:,j]
            out[list(co)[i]+' minus '+list(co)[j]]=dict(delta=vals[i]-vals[j],se=diff.std()*np.sqrt(len(a)-1),
                omissions=[diff.min(),diff.max()])
        return out
    np.savez_compressed(f'ablation{n}.npz',sums=sums,names=list(co),coefficients=mat)
    return dict(holdouts=[stats(t) for t in sums],pooled=stats(np.concatenate(sums)),co={k:v.tolist() for k,v in co.items()})
a={n:isolate(n) for n in [96,108]}
for n,t in a.items():
    for key,x in t['pooled'].items():
        print(n,key,round(x['delta']*1e6,2),round(x['se']*1e6,2))
json.dump(a,open('ablation.json','w'),indent=1)
