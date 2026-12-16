# SPDX-License-Identifier: Apache-2.0
"""Matched contrasts over the same fresh guide draws."""
from arc_lock import *
import hashlib
def locked(name):
    return json.loads((root/(name+'_lock.json')).read_text())
def reduce(name):
    out={}
    for j,arms in locked(name)['pred'].items():
        t=bank(name,int(j))
        for label,d in arms.items():
            out[j+'_'+label]=cost(*t,np.array(d['b']))
    return out
def safety(name):
    a,p=sources(name)
    assert str(a['sha'])==hashlib.sha256(prev.params.read_bytes()).hexdigest()
    x=a['rows'][:,:,2:54].reshape(24,80,26,2)
    v=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    prop=describe(np.stack([v*0,a['proposal']],axis=-1))
    return dict(mode=rhat(v),prop=prop,move=a['rates'][:,0].min())
def report(name,z):
    s=safety(name)
    qual=bool(s['mode']<=1.05 and s['prop']['ok'] and s['move']>0)
    arms={key:describe(t) for key,t in z.items()}
    gains={}
    def diff(key,*tags):
        d=diag([z[t] for t in tags],{i:v for i,v in enumerate([1,-1,-1,1][:len(tags)])})
        d['admit']=bool(qual and valid(d) and all(arms[t]['ok'] for t in tags))
        gains[key]=d
    for j in locked(name)['pred']:
        tag=lambda x:j+'_'+x
        keys=list(locked(name)['pred'][j])
        for name0 in keys:
            if name0!='old':diff(tag(name0),tag('old'),tag(name0))
            if tag(name0)!='16_old':diff('vs16_'+tag(name0),'16_old',tag(name0))
        diff(tag('interaction'),tag('spectral'),tag('old'),tag('fit'),tag('pair'))
    print('sample',s['move'],s['mode'],s['prop']['ok'])
    for key,a in arms.items():
        def fmt(t):return '-' if t not in gains else str(np.round(gains[t]['value'],3))+' '+str(gains[t]['admit'])
        print(key,np.round(a['value'],3),round(a['ess'],3),a['ok'],fmt(key),fmt('vs16_'+key),flush=True)
    for key,d in gains.items():
        if 'interaction' in key:print(key,d['value'],d['admit'])
    return dict(safety=s,arms=arms,gains=gains)
if __name__=='__main__':
    for name in sys.argv[1:]:
        z=reduce(name)
        np.savez_compressed(root/(name+'_arms.npz'),**z)
        save(root/(name+'_results.json'),report(name,z))
