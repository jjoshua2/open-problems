"""Test what part of the spin update helps, including a refit restricted to a global polynomial."""
from project import data,fit
from assess import jk,estimate,block,tail
import numpy as np
from pathlib import Path
import json

def spin(n):
    train=json.load(open(f'fit-{n}.json'))
    x,y,*_=data(n,14901)
    # Preserve dimension so both restricted fits use the original regularizer.
    ident=np.eye(15)
    uni=ident.copy()
    uni[2:-1,2:-1]=1/12
    contrast=ident-uni
    contrast[0,0]=1
    methods={'parent':ident[0]}
    for name,m in [('global',uni),('contrast',contrast)]:
        c=m@np.array(fit(x@m,y@m,n,True)[-1]['coef'])
        methods[name]=(c+ident[0])/2
    c=np.array(train['fits']['history'][-1]['coef'])
    methods['full']=c
    methods['half']=.5*(c+ident[0])
    methods['quarter']=.25*c+.75*ident[0]
    # Same displacement length. Only the twelve exchange coefficients are tied.
    methods['tie_after_fit']=uni@methods['half']
    results=[]
    for f in sorted(Path('sp').glob(f'half{n}-*.npz')):
        raw=np.load(f)
        a,b=raw['X'],raw['Y']
        d={}
        for k,c in methods.items():
            p,h=a@c,b@c
            e,inf,report=estimate(p,h/n)
            # Residual norm squared in total energy units. Evaluate without dividing by local amplitudes.
            var=block((h-n*e[0]*p)**2)/block(p*p)-(n*(e-e[0]))**2
            if k=='parent':base,vinf,v0=e,inf,var
            d[k]=dict(energy=jk(e),paired=jk(e-base),total_variance=jk(var),
                      variance_change=jk(var-v0),weight_ess=report['ess_weight'],tail=report['tail'])
            if k!='parent':d[k]['delta_tail']=tail(inf-vinf)
            print(n,k,'dE',np.round(np.array(jk(e-base))*1e6,1),'var',np.round(jk(var),3))
        results.append(dict(file=f.name,variants=d))
    Path(f'controls-{n}.json').write_text(json.dumps(dict(coefs={k:c.tolist() for k,c in methods.items()},tests=results),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    spin(64)
    spin(96)
