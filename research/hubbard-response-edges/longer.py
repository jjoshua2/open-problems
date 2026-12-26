"""Reproduce all long warm-up paired screens using only archived arrays and NumPy."""
from analyze import paired,save
from joint import data,kernel,local,contrast,STATES
from pathlib import Path
import numpy as np

def compare(ly,seed):
    f=np.load(f'{ly}_{seed}_fresh.npz')
    assert int(f['burn'])==256 and int(f['stride'])==2
    assert f['X'].shape==(32,20,6*ly)
    x,y,r,m=data(ly,seed)
    assert abs(x[...,0,0]-f['ll']).max()<1.e-7
    assert np.all(np.isfinite(x)) and np.all(np.isfinite(y))
    assert np.all((r//2)==np.arange(16)[:,None])
    if ly==32:
        z=np.load('subset1613.npz')
        assert np.array_equal(z['X'],f['X'])
        assert np.array_equal(x[...,1],z['logsign'][...,1])
        assert abs(x[...,0]-z['logsign'][...,0]).max()<1.e-7
        assert abs(x[...,2].reshape(-1,8)[z['keep']]-z['e']).max()<1.e-9
    spec=dict(STATES,three={0:1,1:2**.5,2:1},four={0:1,1:1+2**.5,2:1+2**.5,3:1})
    ks={s:kernel(x,y,r,m,ly,t) for s,t in spec.items()}
    raw={s:local(k,ly,0.) for s,k in ks.items()}
    base=raw['eight' if ly==16 else 'one']
    out=[]
    print(ly,seed,'acceptance and drift',f['info'],'saved logs',abs(x[...,0,0]-f['ll']).max())
    for a,tau in [(0.,1.5),(.06,1.5),(.12,1.5),(.12,3.)]:
        v={s:local(k,ly,a,tau) for s,k in ks.items()}
        for tag,t in v.items():
            # The unfiltered state has no edge penalty, so its largest edge share is undefined.
            if not a:assert np.all(t[...,2:]==0)
            with np.errstate(invalid='raise' if a else 'ignore'):
                row=paired(np.concatenate([base[...,:2],t],-1))
            if not a:
                assert np.isnan(row['max_abs_edge_share'])
                row['max_abs_edge_share']=None
            assert all(v is None or np.isfinite(v) for v in row.values())
            for key,comp in dict(own=raw[tag],vs_pair=v['two'],vs_eight=v['eight'],vs_small=local(ks[tag],ly,.06)).items():
                dd,se,_=contrast((1,t),(-1,comp))
                row[key]=dd
                row[key+'_se']=se
            out.append(dict(ly=ly,seed=seed,trial=tag,a=a,tau=tau,**row))
            if (ly==16 and tag in ['eight','even'] or ly==32 and tag in ['two','three','eight']) and tau==1.5:
                print(ly,tag,a,*(round(row[j]*1e6,1) for j in ['delta','delta_se','unsigned_delta','unsigned_se','vs_pair','vs_pair_se','early_delta','late_delta']))
    return out
if __name__=='__main__':
    save('longer.csv',compare(16,1619)+compare(32,1613))
