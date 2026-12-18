"""Additional seed for the largest observed kinetic gap and the leading radius."""
from spin import *
for r in [70,90]:
    g=Gas(14,r);u=spinvec(r);f=spinfn(g,u)
    seed=650000+100*r
    x,t=f.walk(seed,count=1536)
    ref=g.draw(x=x);z=calc(g,x,u)
    K=5e5/g.n/r**2
    G=ref[:,6:]+z[:,2:]
    e=ref[:,5]-K*(z[:,1]+((ref[:,6:]+G)*z[:,2:]).sum(1))
    kin=1e6/g.n/r*ref[:,4]+K*(G*G).sum(1)
    H=x.shape[:2]
    a=dict(seed=seed,step=t[0],accept=t[1],local=descr(e.reshape(H)),log_rhat=rh((ref[:,0]+z[:,0]).reshape(H)),kinetic_gap=se((e-kin).reshape(H)))
    print(r,a,flush=True)
    record(f'repeat{r}',a)
