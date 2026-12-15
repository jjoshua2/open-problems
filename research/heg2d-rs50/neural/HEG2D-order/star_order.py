# SPDX-License-Identifier: Apache-2.0
"""Commensurate reciprocal stars and their invariant amplitude response."""
from tensor_order import *
from scipy.special import logsumexp
import time
new=[644931,644932,645051,645052]
def stars():
    rows=json.loads((root/'lattices.json').read_text())
    obs=[]
    for row in rows[:4]:
        a,b=np.array(row['Q'])
        obs.append([a,-b,b-a])
    return np.array(obs),np.array([[[5,-1],[1,5]],[[5,1],[1,-5]]])
def fields(x):
    out=[];grad=[]
    for q in stars():
        r=q*2*np.pi
        z=np.exp(1j*np.einsum('nid,abd->nabi',x,r))/np.sqrt(26)
        rho=z.sum(-1)
        p=abs(rho)**2
        g=1j*z[...,None]*r[None,:,:,None,:]
        pg=(2*(rho.conj()[...,None,None]*g).real).reshape(*p.shape,52)
        if q.shape[1]==3:
            h=rho.prod(2).real
            hg=(g*np.roll(rho,1,axis=2)[...,None,None]*np.roll(rho,2,axis=2)[...,None,None]).sum(2).real.reshape(*h.shape,52)
            out.append(h.mean(1));grad.append(hg.mean(1))
            for k in range(3):
                out.append(p[:,:,k].mean(1));grad.append(pg[:,:,k].mean(1))
        mean=p.mean(2);dm=pg.mean(2)
        if q.shape[1]==2:
            out.append(mean.mean(1));grad.append(dm.mean(1))
        for temp in [.5,2.]:
            out.append((logsumexp(temp*mean,axis=1)-np.log(len(q)))/temp-mean.mean(1))
            grad.append(((softmax(temp*mean,axis=1)-1/len(q))[:,:,None]*dm).sum(1))
    return np.stack(out,1),np.stack(grad,1)
def calc(s):
    while not (root/f'phys{s}.npz').exists():time.sleep(3)
    z=np.load(root/f'phys{s}.npz')
    x,u,v=[z[k] for k in ('x','u','v')]
    F,G=map(np.concatenate,zip(*(fields(chunk) for chunk in np.array_split(x,96))))
    H=2e6/DEN*(G@(u-v)[:,:,None])[:,:,0]
    Q=1e6/DEN*(G@G.transpose(0,2,1))
    np.savez(root/f'star{s}.npz',F=F,H=H,Q=Q,e=z['e'],l=z['log'])
    return s
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        for s in pool.map(calc,seeds[:2]+new):print(s,flush=True)
