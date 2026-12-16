# SPDX-License-Identifier: Apache-2.0
"""Repeat both original adaptive warmups with the same seeds."""
import first_map as fm
from first_score import *
from adjust_draw import params as guide_params,cell26
from adjust_score import trials
runs={'longa':'new50','longb':'new50b'}
def sample(key):
    seed=int(np.load('adjust/'+runs[key]+'.npz')['seed'])
    par=guide_params(False,50,True)
    a,q=cell26.draw(par,seed,14400)
    assert np.isfinite(a).all() and q[:,0].min()>0
    print(key,q.mean(0),flush=True)
    z=np.concatenate([a[:,:,:52],2*a[:,:,53:54]],2)
    np.savez_compressed(folder/(key+'.npz'),x=z,rates=q,r=50,seed=seed,offset=np.zeros(1))
def evaluate(key):
    r,x,guide,rates,_=source(key)
    p=initial('warm')
    gp=initial('warm')
    gp[2][:8]+=np.array(json.loads(Path('arc/fresh_lock.json').read_text())['proposal'])
    diff=abs(guide-2*logs(x,gp)).max()
    assert diff<1.e-7
    e,_,g=batch(x,p)
    v=1e6*batch(x,gp)[0]
    z=np.column_stack([2*logs(x,p)-guide,1e6*e]).reshape(24,80,2)
    np.savez_compressed(folder/(key+'_native.npz'),ref=z,proposal=v.reshape(24,80),diff=diff,
                        pressure=[pressure(p,x[::80]),pressure(gp,x[::80])])
    np.savez('.first/'+key+'.npz',ref=g)
    fm.mapped(key,['ref'])
def result(key):
    a=describe(key,'map')
    old,p,t=trials(runs[key])
    new=np.load(folder/(key+'_map.npz'))
    rows={}
    for tag,b,s in [('total','ref','base'),('increment','shape','shape')]:
        z=[old[s],old['shape_dual'],new[b],new['dual']]
        d=cs.diag(z,{0:-1,1:1,2:1,3:-1})
        k=b+'-dual'
        d['admit']=bool(a['gains'][k]['admit'] and cs.valid(d) and all(cs.describe(y)['ok'] for y in z))
        rows[tag]=d
    return dict(scores=a,late_minus_early=rows)
if __name__=='__main__':
    for k in runs:
        if '--sample' in sys.argv:sample(k)
        evaluate(k)
        a=result(k)
        save(k,a)
        print(k,a['scores']['gains']['shape-dual'],a['late_minus_early'],flush=True)
