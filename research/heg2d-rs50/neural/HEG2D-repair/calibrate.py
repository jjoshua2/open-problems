# SPDX-License-Identifier: Apache-2.0
"""Exploratory one-dimensional adjustment using pilot chains only."""
from report import np,old,dev,held,terms,stats,gain,Path,evaluate,unpack,save
from law import P,Q,simple,reference

def row(label):
    if label in ['cap','zero']:
        d=np.load(label+'_motion.npz')
        z=d['z'][:,:,1]
        K=np.empty((*z.shape[:2],4,4))
        i,j=np.triu_indices(4)
        K[:,:,i,j]=K[:,:,j,i]=z[:,:,10:]
        return (z[:,:,0],z[:,:,1],z[:,:,2:6],z[:,:,6:10],K),d['ids'],'26_P_13_13_50'
    root=Path('.') if label in held else old
    z=np.load(root/'archive'/(label+'.npz'))['z'][:,:,1]
    return unpack(z),np.arange(8),label

def tune(label):
    r,ids,s=row(label)
    def metric(which,a):
        return stats(evaluate(tuple(v[which] for v in r),a[ids]))
    pilot=slice(0,16)
    check=slice(16,None)
    best=metric(pilot,reference)
    choices=[]
    # One parameter and one fixed formula for all architectures.
    for p in np.arange(1.,4.01,.125):
        a=p*P+Q/p
        v=metric(pilot,a)
        g,se=gain(v,best)
        if v[3]>=.15 and v[5]<.25:choices.append((g-se,p,a))
    _,p,a=max(choices,key=lambda q:q[0])
    m=metric(check,a)
    return dict(p=p,ess=m[3],**{'vs_'+k:gain(m,metric(check,b)) for k,b in terms(s).items()})

if __name__=='__main__':
    d={k:tune(k) for k in dev+held+['cap','zero']}
    for k,v in d.items():
        print(k,'%.3f ESS %.2f vs ref %.2f±%.2f vs static %.2f±%.2f vs spectral %.2f±%.2f'%(v['p'],v['ess'],*v['vs_reference'],*v['vs_reciprocal'],*v['vs_spectral']))
    save('calibration.json',d)
