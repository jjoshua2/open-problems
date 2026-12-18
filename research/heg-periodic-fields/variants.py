"""Check every packaged alternative against the fused local-energy implementation."""
from combined import *
from state import params_for, numpy_batch
def audit(item,variant):
    g=Gas(*map(int,item.split('_')))
    instance=dict(model=f'HEG{g.d}D',lattice='sc' if g.d==3 else 'square',
                  params=dict(rs=g.r,N_up=g.u,N_dn=g.n-g.u))
    p=params_for(instance,variant)
    s=coeff(g) if variant=='combined' else None
    x=np.load(g.path.replace('params','configs'))['x'].reshape(-1,g.d*g.n)
    y=g.draw(x=x/g.r,trial=p['correction'],spec=s)
    sign,v=numpy_batch(instance,p,x)
    assert (sign==y[:,1]).all()
    err=float(abs(v-y[:,0]).max())
    assert err<1e-8
    return err
if __name__=='__main__':
    trials=dict(combined=[k for k in train+test if k.startswith('14_')],
                bridge=['14_40','14_70','14_90'],refit=list(json.load(open('refit.json'))))
    results={v:{item:audit(item,v) for item in items} for v,items in trials.items()}
    print(results)
    json.dump(results,open('results/variants.json','w'),indent=1)
