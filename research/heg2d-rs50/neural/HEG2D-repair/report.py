# SPDX-License-Identifier: Apache-2.0
"""Energy and overlap reports. Positive changes are savings per electron in microhartree."""
from pathlib import Path
import json,sys,hashlib
import numpy as np
from scipy.stats import norm,rankdata
from equations import evaluate,stats,unpack
from law import held,terms
old=Path('../HEG2D-hierarchy')
dev=['21_P_21_0_10','26_P_13_13_10','21_P_21_0_20','26_P_13_13_20',
     '21_P_21_0_30','26_P_13_13_30','37_P_37_0_30','42_P_21_21_30']

def save(name,data):
    p=Path(name)
    if '--write' in sys.argv:p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    def check(a,b):
        if isinstance(a,dict):
            assert a.keys()==b.keys()
            for k in a:check(a[k],b[k])
        else:np.testing.assert_allclose(a,b,rtol=1.e-7,atol=1.e-7)
    check(data,json.loads(p.read_text()))

def rhat(y):
    def split(v):
        v=v.reshape(-1,v.shape[1]//2)
        z=norm.ppf((rankdata(v)-.375)/(v.size+.25)).reshape(v.shape)
        return np.sqrt(1-1/z.shape[1]+np.var(z.mean(1),ddof=1)/np.mean(z.var(1,ddof=1)))
    return max(split(y),split(abs(y-np.median(y))))

def se(x):return x.std(ddof=1)/np.sqrt(x.size)
def blocks(z):
    return max(se(z.reshape(-1,h).mean(1)) for h in [5,10,20,40,60,80,120,240,z.shape[1]] if z.shape[1]%h==0)
def gain(a,b):
    loo=b[2]-a[2]
    return [b[0]-a[0],max((len(loo)-1)*se(loo),blocks(b[1]-a[1]))]

def trial(label):
    path=Path('.') if label in held else old
    r=np.load(path/'archive'/(label+'.npz'))
    assert str(r['sha'])==hashlib.sha256((path/'models'/label/'params.npz').read_bytes()).hexdigest()
    b=r['base']
    row=unpack(r['z'][:,:,1])
    m={'start':stats(b)}
    m.update({k:stats(evaluate(row,a)) for k,a in terms(label).items()})
    out=dict(rhat=rhat(b[:,:,1]),accept=r['rates'].mean(0).tolist())
    for k,v in m.items():
        out[k]=dict(energy=v[0],relative_ess=v[3],max_chain=v[5],max_weight=v[4],
                    **{'vs_'+ref:gain(v,t) for ref,t in m.items()})
    return out

def capped_stats(r,i,threshold=None):
    A,M,K=r['f'][:,:,i,:].transpose(2,0,1)
    if threshold is not None:
        t=np.maximum(A-threshold,0.)
        z=1+t**2
        A=A-t+t/np.sqrt(z)
        g=z**(-1.5)
        h=-3*t*z**(-2.5)
        M,K=g*M,(g**2+h)*K
    return stats(np.stack([2*(A-r['f'][:,:,0,0]),r['e']+M+K],axis=-1))

def repair():
    result={}
    for key in ['cap','zero']:
        r=np.load(key+'.npz')
        assert str(r['sha'])==hashlib.sha256(Path('../bf2_frozen.npz').read_bytes()).hexdigest()
        e=r['e']+r['gain']*r['f'][:,:,0,1:].sum(2)
        out=dict(peak=r['peak'].max(),accept=r['rates'].mean(0).tolist())
        for name,sl in [('spread',slice(0,None,2)),('compressed',slice(1,None,2)),('all',slice(None))]:
            a=e[sl]
            out[name]=dict(energy=a.mean(),se=blocks(a),sd=a.std(ddof=1),rhat=rhat(a),
                     halves=a.reshape(len(a),2,-1).mean((0,2)).tolist(),
                     **{v:[r[v][sl].mean(),rhat(r[v][sl])] for v in ('spin','mode')})
        y,z=out['spread'],out['compressed']
        out['start_gap']=[y['energy']-z['energy'],np.hypot(y['se'],z['se'])]
        result[key]=out
        print(key,out['all'],out['start_gap'])
        if key=='cap':
            base=capped_stats(r,0)
            assert abs(e.mean()-base[0])<1.e-8
            scan={}
            for i,B in enumerate(r['limits'][1:],1):
                m=capped_stats(r,i)
                scan[str(B)]=[ *gain(m,base),m[3]]
            for T in [6.5,5.2,4.333333333333333]:
                m=capped_stats(r,0,T)
                scan['total_'+str(T)]=[*gain(m,base),m[3]]
            result['scan']=scan
            print(scan)
    a,b=result['cap']['all'],result['zero']['all']
    result['saving']=[b['energy']-a['energy'],np.hypot(a['se'],b['se'])]
    print('saved',result['saving'])
    return result
if __name__=='__main__':
    save('repair.json',repair())
    if '--repair' not in sys.argv:
        data={s:trial(s) for s in dev+held}
        save('prediction.json',data)
        for s,r in data.items():
            v=r['reciprocal']
            print(s,'rhat %.3f ESS %.3f max chain %.3f vs start %+.2f±%.2f vs ref %+.2f±%.2f vs spectral %+.2f±%.2f spin adds %+.2f±%.2f'%(
                r['rhat'],v['relative_ess'],v['max_chain'],*v['vs_start'],*v['vs_reference'],*v['vs_spectral'],*r['spin']['vs_reciprocal']))
