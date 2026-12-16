# SPDX-License-Identifier: Apache-2.0
"""Time and chain splits for the constrained response and its controls."""
import numpy as np
import sys,hashlib
from pathlib import Path
from equations import evaluate,stats
from report import save,gain,rhat,blocks
from response import solve,reference,spectral,reciprocal,matrix
from build_neural import reduce,durations
from draw import densities
plain=['21_P_21_0_5','26_P_13_13_5']
strengths=[0.,.25,.5,.75,1.]
def case(label,index=1):
    if label in plain:
        r=np.load('archive/'+label+'.npz')
        assert str(r['sha'])==hashlib.sha256(Path('models',label,'params.npz').read_bytes()).hexdigest()
        z=r['z']
        K=np.empty((*z.shape[:2],4,4))
        i,j=np.triu_indices(4)
        K[:,:,i,j]=K[:,:,j,i]=z[:,:,10:]
        return 5,(z[:,:,0],z[:,:,1],z[:,:,2:6],z[:,:,6:10],K),np.stack([0*r['e'],r['e']],axis=-1)
    name,s=label.split('_')
    d=float(s)-.5
    r=np.load('archive/'+name+'.npz')
    assert str(r['sha'])==hashlib.sha256(Path('../bf2_frozen.npz').read_bytes()).hexdigest()
    a=r['a']
    z=np.load(f'archive/{name}_{index}.npz')['z']
    base=np.stack([2*d*a[:,:,1],a[:,:,0]+d*a[:,:,2]+d*d*a[:,:,3]],axis=-1)
    return int(name[1:]),reduce(z,a,d),base

def score(row,base,rs):
    cut=len(base)//2
    train=tuple(a[:cut] for a in row)
    valid=tuple(a[cut:] for a in row)
    model=solve(train)
    states=dict(reference=reference,reciprocal=reciprocal(rs),spectral=spectral,
                pair=solve(train,True),motion_only=np.zeros(4),response=model)
    ys={'start':base[cut:]}
    ys.update({k:evaluate(valid,a) for k,a in states.items()})
    m={k:stats(y) for k,y in ys.items()}
    contrasts={k:gain(m['response'],v) for k,v in m.items()}
    report={k:dict(energy=v[0],ess=v[3],peak=v[4],chain=v[5],vs_start=gain(v,m['start'])) for k,v in m.items()}
    a,b=m['response'],m['reciprocal']
    loo=b[2]-a[2]
    split=[]
    for sl in [np.s_[::2],np.s_[1::2],np.s_[:,:len(base[0])//2],np.s_[:,len(base[0])//2:]]:
        split.append(gain(stats(ys['response'][sl]),stats(ys['reciprocal'][sl])))
    return dict(coefficients=model.tolist(),pair=states['pair'].tolist(),eigenvalues=np.linalg.eigvalsh(matrix(model)).tolist(),
                rhat=rhat(base[:,:,1]),versus=contrasts,arms=report,loo=[loo.min(),loo.max()],splits=split)

def run(label,index=1):
    rs,row,base=case(label,index)
    out=score(row,base,rs)
    v=out['versus']
    m=out['arms']['response']
    print(label,np.round(out['coefficients'],2),'ESS %.2f chain %.2f rec %+.2f±%.2f spec %+.2f±%.2f ref %+.2f±%.2f base %+.2f±%.2f pair %+.2f±%.2f'%(
        m['ess'],m['chain'],*v['reciprocal'],*v['spectral'],*v['reference'],*v['start'],*v['pair']))
    return out

if __name__=='__main__':
    if '--plain' in sys.argv:
        save('plain.json',{s:run(s) for s in plain})
    else:
        save('neural.json',{f'n{rs}_{a}':run(f'n{rs}_{a}') for rs in densities for a in strengths})
