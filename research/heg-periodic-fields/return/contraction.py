"""Measure the likelihood of a compressed configuration without dividing by nodal values."""
from confirm import *
def ratios(x,w):
    # Per-chain jackknife of weighted cell-event probabilities.
    a=(x[:,:,None]*w).sum(1)
    b=w.sum(1)
    jk=(a.sum(0)-a)/(b.sum(0)-b)
    return dict(value=(a.sum(0)/b.sum(0)).tolist(),se=(jk.std(0)*np.sqrt(len(x)-1)).tolist())
def run(item):
    g=Gas(*map(int,item.split('_')))
    y=np.load('../banks/'+item+'_fresh.npy')
    D=np.load('../banks/'+item+'_new_d.npy')
    labels=json.load(open(root/f'checks/{item}.json'))['labels']
    idx=[labels.index(x) for x in ['base','grok','pairs3d','all']]
    w=np.exp(2*D[:,:,idx,0])
    x=y[:,:,7:].reshape(*y.shape[:2],g.n,g.d)/g.L
    a=np.sort(x%1,axis=2)
    gaps=np.diff(a,axis=2,append=a[:,:,:1]+1)
    # A common periodic translation can place all particles in a box with
    # side c iff the complement fits into a gap on every axis.
    out={}
    for c in [.5,.7,.85,.9,.95]:
        P=np.maximum(0.,gaps-(1-c)).sum(2).prod(2)
        out[c]=dict(**ratios(P,w),nonzero=int((P>0).sum()))
    mode=np.mean(abs(np.exp(2j*np.pi*x).mean(2))**2,2)
    out['lowest_mode']=ratios(mode,w)
    out['labels']=[labels[i] for i in idx]
    return out
if __name__=='__main__':
    data={k:run(k) for k in frozen}
    for k,v in data.items():
        print(k,v[.85]['nonzero'],v[.85]['value'],np.array(v['lowest_mode']['value']).round(6))
    json.dump(data,open(root/'checks/contraction.json','w'),indent=1)
