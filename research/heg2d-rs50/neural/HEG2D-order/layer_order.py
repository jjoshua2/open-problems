# SPDX-License-Identifier: Apache-2.0
"""Recompute charge response after compact flow, allowing another independent radial displacement."""
from finite_coupled import *
from peaks_order import seeds,root as folder
def getphys(s):
    z=np.load(folder/f'phys{s}.npz')
    return tuple(z[k] for k in ['x','u','v','e','w','log'])
def job(t):
    s,i=t
    row=getphys(s)
    sub=np.where(restrict('charge'))[0]
    prob=softmax(row[5]);E=prob@row[3]
    L=V=H=R=0
    for j in range(i,i+1200,24):
        sl=slice(j,j+24)
        l,ll,c,cc=deriv(block(row,sl))
        l=l[:,sub];c=c[:,sub];cc=cc[:,sub][:,:,sub]
        p=prob[sl];e=row[3][sl]-E
        r=c+l*e[:,None]
        L+=p@l;R+=p@r
        V+=l.T@(p[:,None]*l)
        h=r.T@(p[:,None]*l)
        H+=np.einsum('i,ijk->jk',p,cc)+h+h.T-l.T@((p*e)[:,None]*l)
        H[-6:,-6:]+=np.einsum('i,ijk->jk',p*e,ll[:,:6,:6])
    return L,V,H,R
def run():
    with ProcessPoolExecutor(5) as pool:
        jobs=pool.map(job,[(s,i) for s in seeds[:2] for i in range(0,9600,1200)])
        rows=[]
        for s in seeds[:2]:
            L,V,H,R=[sum(t) for t in zip(*(next(jobs) for _ in range(8)))]
            rows.append((R,H-np.outer(L,R)-np.outer(R,L),V-np.outer(L,L)))
    a,h,v=np.mean([u[0] for u in rows],0),np.mean([u[1] for u in rows],0),np.mean([u[2] for u in rows],0)
    np.savez(folder/'response.npz',a=a,h=h,v=v)
    for r in [.3,.1,.05,.02,.01]:
        for w in [0.,2.,5.]:
            t=np.linalg.solve(h+r*np.diag(np.maximum(.01,h.diagonal()))+w*v,-a)
            print(r,w,round(a@t+.5*t@h@t,4),np.round(t[-6:],3),round(np.sqrt(t@v@t),3),round(bound(np.r_[t[-6:],np.zeros(6)]),3),flush=True)
if __name__=='__main__':run()
