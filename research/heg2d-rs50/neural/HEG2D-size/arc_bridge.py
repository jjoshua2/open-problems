# SPDX-License-Identifier: Apache-2.0
"""Single additional pilot with the displacement cap as a sampling coordinate."""
from arc_overlap import *
import refine_cap_draw as rd
def setup():
    d=locked('far')
    p=json.loads((root/'overlap.json').read_text())['28']['9']['b']
    d.update(proposal=p[:8],cap_shift=p[8])
    return d
def sample(name="bridge",seed=1781800,parameters=rd.params,ratio=1.):
    plan=locked(name)
    par=parameters()
    par[2][:8]+=np.array(plan['proposal'])
    g=1+plan['cap_shift']
    assert 0<=g<=1
    a,rates=rd.draw(par,seed,g,24,80,4800,64)
    assert np.isfinite(a).all()
    raw=a.reshape(-1,55)
    z=rd.evaluate(raw,parameters()).reshape(24,80,106)
    # Proposal baseline evaluation is reconstructed from the cap log gradient and Laplacian.
    e=rd.evaluate(raw,par).reshape(24,80,106)
    f=e.reshape(-1,106)
    C=[]
    for i,r in enumerate(f):
        c,h,t=rd.capped(rd.field(r[2:54].copy().reshape(26,2),par[1],par[-1]),4.)
        C.append(c)
        r[0]-=prev.s*((g-1)*(t+2*r[54:]@h)+(g-1)**2*(h@h))
    if ratio!=1.:
        for y in [z,e]:
            y[:,:,0]=(y[:,:,0]-1e6*y[:,:,1])/ratio**2+1e6*y[:,:,1]/ratio
            y[:,:,1]/=ratio
    assert np.isfinite(z).all() and np.isfinite(e).all()
    np.savez_compressed(root/(name+'.npz'),rows=z,rates=rates,seed=seed,cap=np.array(C),
                        sha=rd.hashlib.sha256(rd.src.read_bytes()).hexdigest(),log=a[:,:,53],proposal=e[:,:,0])
def bridge(name='bridge',key=k):
    plan=locked(name)
    raw_bank(name,list(map(int,plan['pred'])),key)
    t,_=sources(name)
    out=reduce(name)
    for z in out.values():z[:,:,0]-=2*plan['cap_shift']*t['cap'].reshape(24,80)
    return out
if __name__=='__main__':
    if sys.argv[1]=='lock':save(root/'bridge_lock.json',setup())
    elif sys.argv[1]=='sample':sample()
    else:
        z=bridge()
        np.savez_compressed(root/'bridge_arms.npz',**z)
        save(root/'bridge_results.json',report('bridge',z))
