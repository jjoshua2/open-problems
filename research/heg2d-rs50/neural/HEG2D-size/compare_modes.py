# SPDX-License-Identifier: Apache-2.0
"""Raw forecasts, controls, closure errors and sample support. No refitting."""
import collective as c, challenge, corner_change as cc, projected as pj, predict25 as ft
from replay import read
from base import *
from base import _closed_shell
import liquid

def finite(k):
    n,r,up,L=box(k)
    v=np.array([(a,b) for a in range(38) for b in range(-37,38) if a or b>0])
    q=np.linalg.norm(v,axis=1)*np.sqrt(4*np.pi/n)
    O=np.ones_like(q)
    for count in [up,n-up]:
        if count:
            m=_closed_shell(count,2*np.pi)
            occ=set(map(tuple,np.vstack([m,-m,[[0,0]]]).astype(int)))
            O-=np.array([sum((x+i,y+j) in occ for x,y in occ)/n for i,j in v])
    out={}
    for tag,s in [('flat',1.),('ideal',O)]:
        S,h,M,P,Q=c.fields_q(q,r,s)
        out[tag]={j:c.harmonic(S,h,A,0)@(1e6/n*(q/r)**2) for j,A in c.amps(h,P,Q).items()}
    return out

def convergence(k):
    _,p,b=ft.trial(k)
    out={}
    for m in [64,96,128,192]:
        _,_,it,err=liquid.solve(k,p,m)
        assert err<1.e-9
        out[str(m)]=[it,err,liquid.conditional(k,p,b,m)[0][-1]]
    return out

def study():
    costs=read('cost_changes')
    out={}
    for name in cc.names+[challenge.name]:
        if name==challenge.name:
            challenge.activate()
            costs[name]=read('changes12')
        k=pj.cases[name][1]
        a=costs[name]
        d=read('projected/'+name)
        model=c.cell(name)
        obs=np.array([a['delta'][j]['value'][0] for j in cc.dp.labels])
        errs={j:v['harmonic']-obs for j,v in model.items()}
        valid=all(a[j]['ok'] for j in ['normal','doubled','delta'])
        out[name]=dict(model=model,observed=obs,residual=errs,valid=valid,finite=finite(k))
        if name.startswith('test'):
            out[name]['grids']=convergence(k)
            assert not d['direct']['flags']
            assert d['gain_vs_base']['pass_stats']
            assert all(d[j]['ok'] for j in ('gain','W','H','WH','gain_vs_reciprocal_quarter'))
            assert d['optimum_ok'] and valid
        print(name,valid,np.round(obs,2),np.round(errs['spectral'],2),flush=True)
    dev=[n for n in pj.converted+['test29','test37'] if out[n]['valid']]
    out['mae']={j:np.mean([abs(out[n]['residual'][j]) for n in dev],axis=0) for j in model}
    out['mae_cells']=dev
    return out

if __name__=='__main__':save('mode_comparison.json',study())
