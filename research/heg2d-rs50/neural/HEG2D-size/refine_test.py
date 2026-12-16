# SPDX-License-Identifier: Apache-2.0
"""Reuse archived draws and test frozen changes without touching earlier banks."""
from refine_lock import *
import refine_dev as dev
import size_eval,hashlib
from audit import diag
from projected import describe,valid
import forecast_new as fw
import angular26
def fresh(r):
    k=cell(r)
    v=np.load(root/(k+'.npz'))['rows']
    raw=v.reshape(-1,v.shape[-1])
    def part(x):
        z=fw.batch(k,x)
        xx,u=positions(x,26)
        a=mb.moments(xx,u,k,np.zeros(8))
        return np.column_stack([z[:,0],z[:,7],a])
    m=np.vstack([part(raw[i:i+32]) for i in range(0,len(raw),32)]).reshape(24,80,-1)
    np.testing.assert_allclose(m[:,:,1],v[:,:,0])
    z=mb.evaluate(m[:,:,2:],profile(k))
    return [z,*source(root,k)]
def cached(r):return list(np.load(f'.refine-cache/fresh{r}.npz').values())
def record(r):
    t=fresh(r)
    np.savez(f'.refine-cache/fresh{r}.npz',**dict(zip('zalh',t)))
def check(tag,r,t,archive=False):
    path,k=mb.cases[dev.cases[tag]] if archive else (root,cell(r))
    raw=np.load(Path(path,k+'.npz'))
    if not archive:assert str(raw['sha'])==hashlib.sha256(state(r).read_bytes()).hexdigest()
    n,r,up,L=box(k)
    x=raw['rows'][:,:,2:2+2*n].reshape(24,80,n,2)
    low=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    rh=rhat(low)
    move=raw['rates'][:,0].min()
    z={key:cost(*t,b) for key,b in models(r).items() if r!=30 or key not in ('constant','linear')}
    z['base']=np.stack([np.zeros_like(low),raw['rows'][:,:,0]],axis=-1)
    arms={j:describe(a) for j,a in z.items()}
    ok=rh<=1.05 and move>0 and arms['base']['ok']
    def gain(signs):
        g=diag(list(z.values()),{list(z).index(j):v for j,v in signs.items()})
        g['ok_sampling']=bool(ok and valid(g) and all(arms[j]['ok'] for j in signs))
        return g
    gains={j:gain({'flat':1,j:-1}) for j in z if j not in ['flat','base']}
    gains['interaction']=gain({'flat':-1,'angular':-1,'vector':1,'shear':1})
    for j in ['vector','shear','base']:
        gains['over_'+j]=gain({j:1,'angular':-1})
    g,h=response(*t)
    b=models(r)['angular']
    ans=dict(k=k,mode_rhat=rh,move=move,arms=arms,gains=gains,
        quadratic=[-g@b,b@h@b],cross=2*models(r)['vector']@h@models(r)['shear'],
        metric_multiplier=-g@b/(2*b@h@b))
    print(tag,'move/rhat',move,rh,'flat',arms['flat']['value'],'angular',arms['angular']['value'],'quadratic',ans['quadratic'],ans['cross'])
    for j,d in gains.items():print(j,np.round(d['value'],3),d['ok_sampling'],round(arms.get(j,arms['angular'])['ess'],3),flush=True)
    return ans
if __name__=='__main__':
    if sys.argv[1]=='archive':
        dev.spin_run.activate()
        save(root/'archive.json',{n:check(n,None,dev.load(n),True) for n in dev.cases})
    else:
        for x in sys.argv[2:]:
            r=int(x)
            if sys.argv[1]=='build':record(r)
            save(root/f'score{r}.json',check(x,r,cached(r)))
