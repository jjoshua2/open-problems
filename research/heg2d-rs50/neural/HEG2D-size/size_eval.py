# SPDX-License-Identifier: Apache-2.0
"""Evaluate locked size-only transfers and optional Fourier controls."""
from size_rule import *
import forecast_new as fw
from data import archived,evaluate
from audit import diag,terms
from state_capped import _g_shells
import carrier,hashlib,sys

def measure(k,z,folder='draws',state=None):
    if state is None:state=Path('models',k,'params.npz')
    x=np.load(Path(folder,k+'.npz'))
    assert str(x['sha'])==hashlib.sha256(state.read_bytes()).hexdigest()
    n,r,up,L=box(k)
    p=x['rows'][:,:,2:2+2*n].copy().reshape(24,80,n,2)
    mode=(abs(np.exp(2j*np.pi*p).mean(2))**2).mean(2)
    d=fw.report(z)
    d.update(min_move=x['rates'][:,0].min(),acceptance=x['rates'].mean(0),mode_rhat=rhat(mode))
    d['diag']={j:diag(z,c) for j,c in dict(terms,rec={5:1},rec_fix={7:1}).items()}
    def diff(a,b):
        m,s=contrast([a],[1])
        n,t=contrast([b],[1])
        return [m-n,np.hypot(s,t)]
    if k in cells:
        a,rows=archived(k)
        y=evaluate(rows[-1],reciprocal(30))
        d['minus_fitted']=dict(base=diff(z[0],a),rec=diff(z[5],y),rec_fix_vs_base=diff(z[7],a))
        d['fitted']={j:dict(value=contrast([v],[1]),ess=stats(v)[3],peak=stats(v)[5]) for j,v in [('base',a),('rec',y)]}
        local=tangent/('follow' if n==42 else 'repeat')
        t=np.load(local/(k+'_arms.npz'))['z']
        d['minus_local']={j:diff(z[i],t[i]) for i,j in [(0,'base'),(5,'rec'),(7,'rec_fix')]}
    pred=json.loads((tangent/'repeat.json').read_text())[source(k)]
    d['forecast_z']={j:(d[j][0]-pred[j][0])/np.hypot(d[j][1],pred[j][1])
                     for j in ['map','amplitude','interaction','both']}
    d['worst']=[min(v['ess'] for v in d['arms'].values()),max(v['peak'] for v in d['arms'].values()),
                max(v['rhat'] for v in d['diag'].values()),max(max(v['split_z']) for v in d['diag'].values())]
    d['flags']=[j for j,v in d['diag'].items() if max(v['split_z'])>3 or v['rhat']>1.05]
    if d['mode_rhat']>1.05:d['flags'].append('low mode')
    if d['worst'][0]<.15 or d['worst'][1]>.25:d['flags'].append('weights')
    if d['min_move']<=0:d['flags'].append('stuck')
    print(k,d.get('minus_fitted'),d['worst'],d['flags'],d['forecast_z'],flush=True)
    return d

def delta_fn(cand,ref):
    gs=_g_shells(1.,8)
    vec=np.vstack(gs)
    coeff=np.repeat(np.stack([v-ref for v in cand.values()]),[len(g) for g in gs],axis=1).T
    def diffs(x,k,tag=None):
        t=x@vec.T
        c,s=np.cos(t),np.sin(t)
        C,S=c.sum(1),s.sum(1)
        f=.5*(C*C+S*S-x.shape[1])@coeff
        g=np.einsum('nij,jd,jh->nidh',c*S[:,None]-s*C[:,None],vec,coeff)
        return f,g.reshape(len(x),x.shape[1]*2,-1)
    return diffs

def run(k,folder='draws',state=None):
    raw=np.load(Path(folder,k+'.npz'))['rows']
    f=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([fw.batch(k,f[i:i+32]) for i in range(0,len(f),32)])
    z=z.reshape(*raw.shape[:2],8,2).transpose(2,0,1,3)
    np.savez_compressed(Path(folder,k+'_arms.npz'),z=z)
    return measure(k,z,folder,state)

def controls(k,cand,folder='draws',state=None):
    raw=np.load(Path(folder,k+'.npz'))['rows']
    f=raw.reshape(-1,raw.shape[-1])
    if state is None:state=Path('models',k,'params.npz')
    orig=carrier.deltas
    try:
        carrier.deltas=delta_fn(cand,np.load(state)['p'])
        z=np.vstack([carrier.batch2(k,f[i:i+32]) for i in range(0,len(f),32)])
    finally:
        carrier.deltas=orig
    z=z.reshape(*raw.shape[:2],3,len(cand),2)
    np.savez_compressed(Path(folder,k+'_ctrl.npz'),z=z)
    return control_stats(k,z,cand,folder)

def control_stats(k,z,cand,folder):
    saved=np.load(Path(folder,k+'_arms.npz'))['z']
    np.testing.assert_allclose(z[:,:,:,0],saved[[0,5,7]].transpose(1,2,0,3),atol=1e-7,rtol=0)
    d={}
    for i,label in enumerate(cand):
        if not i:continue
        d[label]={j:change(z[:,:,t,i],z[:,:,t,0],True) for t,j in enumerate(['base','rec','rec_fix'])}
        print(k,label,*[np.round([*a['gain'],a['ess'],a['peak']],3) for a in d[label].values()],flush=True)
    return d
if __name__=='__main__':
    save('results.json',{k:run(k) for k in cells})
    save('controls.json',{k:controls(k,candidates(k)) for k in cells})
