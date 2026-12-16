# SPDX-License-Identifier: Apache-2.0
"""Recompute forecasts, diagnostics and direct comparisons from saved arrays."""
from kernel35 import *
import forecast_new as fw
import hashlib

terms=dict(base={0:1},map={1:1,2:-1},amplitude={1:1,3:-1},
           interaction={1:-1,2:1,3:1,4:-1},both={1:1,4:-1},
           reciprocal={5:1,7:-1},rec_vs_base={0:1,5:-1},fixed_vs_base={0:1,7:-1})
def diag(z,c):
    ys=[z[i] for i in c]
    co=list(c.values())
    est,err=contrast(ys,co)
    a=[stats(y) for y in ys]
    inf,loo=[sum(v*b[i] for v,b in zip(co,a)) for i in (1,2)]
    s=[contrast([y[t] for y in ys],co) for t in splits]
    diffs=[abs(x[0]-y[0])/np.hypot(x[1],y[1]) for x,y in zip(s[::2],s[1::2])]
    return dict(value=[est,err],loo=[loo.min(),loo.max()],rhat=rhat(inf),splits=s,split_z=diffs)

def compare(k):
    n,r,up,L=box(k)
    f='via23' if k in far else 'forecasts'
    ext=str(r) if k in test else ''
    p=np.load(f+'/'+k+'.npz')['z']
    a=np.load('observations/'+k+'.npz')['z']
    x=raw_data(k)
    sha=hashlib.sha256(Path('models',k,'params.npz').read_bytes()).hexdigest()
    assert str(x['sha'])==sha
    pos=x['rows'][:,:,2:2+2*n].copy().reshape(24,80,n,2)
    mode=(abs(np.exp(2j*np.pi*pos).mean(2))**2).mean(2)
    out=dict(min_move=x['rates'][:,0].min(),acceptance=x['rates'].mean(0),mode_rhat=rhat(mode))
    flags=[]
    if out['min_move']<=0:flags.append('stuck')
    if out['mode_rhat']>1.05:flags.append('mode rhat')
    for name,z,fn in [('pred',p,f+('' if k in far else ext)),('obs',a,'observations'+ext)]:
        d={j:diag(z,c) for j,c in terms.items()}
        s=fw.report(z)
        ref=json.loads(Path(fn+'.json').read_text())[k]
        for j in ['map','amplitude','interaction','both','reciprocal']:
            v=ref[j] if j!='reciprocal' else ref[j]['gain']
            np.testing.assert_allclose(d[j]['value'],v,atol=1e-7,rtol=0)
        mn=min(v['ess'] for v in s['arms'].values())
        mx=max(v['peak'] for v in s['arms'].values())
        if mn<.15 or mx>.25:flags.append(name+' overlap')
        for j,v in d.items():
            if v['rhat']>1.05:flags.append(name+' '+j+' rhat')
            if max(v['split_z'])>3:flags.append(name+' '+j+' split')
        d.update(min_ess=mn,max_mass=mx)
        out[name]=d
    out['zscore']={}
    for j in terms:
        (a1,a2),(b1,b2)=[out[label][j]['value'] for label in ['pred','obs']]
        out['zscore'][j]=(b1-a1)/np.hypot(a2,b2)
    h=10/r
    out['laws']=dict(power=150*h**(4/3),crossover=253.19768877464136*h**1.5/(1+.6948036092735385*np.sqrt(h)))
    out['flags']=flags
    print(k,flags,'rh',round(max(v['rhat'] for j,v in out['obs'].items() if j in terms),4),
          'mode',round(out['mode_rhat'],4),'z',np.round(list(out['zscore'].values()),2),flush=True)
    return out
if __name__=='__main__':
    all_cases={k:compare(k) for k in new+test if Path('observations',k+'.npz').exists()}
    save('audit.json',all_cases)
