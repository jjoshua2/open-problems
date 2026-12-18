"""Independent Ewald sum with a changed split and a differential kinetic check."""
from targets import *
from scipy.special import erfc
def potential(g,x):
    n=g.n
    a=4.35/g.L
    q=x.reshape(n,2)
    # Full reciprocal grid. Include both signs, restoring the factor one half.
    h=np.mgrid[-12:13,-12:13].reshape(2,-1).T*2*np.pi/g.L
    h=h[(h**2).sum(1)>0]
    k=np.linalg.norm(h,axis=1)
    rho=np.exp(1j*q@h.T).sum(0)
    recip=np.pi/g.L**2*(erfc(k/(2*a))/k)@abs(rho)**2
    d=(q[:,None]-q).reshape(-1,2)
    d-=g.L*np.round(d/g.L)
    v=0.
    for i in range(-2,3):
        for j in range(-2,3):
            r=np.linalg.norm(d+g.L*np.array([i,j]),axis=1)
            r=r[r>0];v+=.5*(erfc(a*r)/r).sum()
    return v+recip-(n*a+n*n*np.pi/(a*g.L**2))/np.sqrt(np.pi)
def run(item):
    g,y=dataset(item)
    x=y[0,0,7:]
    b=g.draw(x=x)[0]
    d=np.eye(2*g.n)*2e-5
    lap=0.
    for j,c in [(1,8),(-1,-8),(2,-1),(-2,1)]:
        lap+=c*np.trace(g.draw(x=x+j*d)[:,6:])/(12*2e-5)
    dp=abs(potential(g,x)-b[4])*1e6/g.r/g.n
    dk=abs(lap-b[2])*5e5/g.r**2/g.n
    print(item,dp,dk,flush=True)
    assert max(dp,dk)<1.e-3
    return dict(potential_error=dp,kinetic_error=dk)
if __name__=='__main__':
    ans={f'{n}_{r}':run(f'{n}_{r}') for n,r in paths}
    json.dump(ans,open(root/'checks/audit.json','w'),indent=1)
