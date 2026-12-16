# SPDX-License-Identifier: Apache-2.0
"""Two ideal Fermi disks and the matrix square-root plasmon closure."""
from spin_plan import *
from base import _closed_shell
def kernels(k,bal,p,cut=16):
    n,r,up,L=box(k)
    q,O=modes(k,cut)
    q0,O0=modes(bal,cut)
    np.testing.assert_allclose(q,q0)
    modes2=np.array([(i,j) for i in range(cut+1) for j in range(-cut,cut+1) if i or j>0])
    def ideal(count):
        m=_closed_shell(count,2*np.pi)
        occ=np.vstack([m,-m,[[0,0]]]).astype(int)
        a,c=np.unique((occ[None]-occ[:,None]).reshape(-1,2),axis=0,return_counts=True)
        z=np.zeros((2*cut+1,2*cut+1))
        z[tuple(a.T)]=c
        return 1.-z[tuple(modes2.T)]/count
    e=np.sqrt(np.array([up,n-up])/n)
    d=e*np.array([1,-1])
    E=np.outer(e,e)
    D=np.outer(d,d)
    J=np.eye(2)
    o=np.stack([ideal(up),ideal(n-up)],axis=1)
    np.testing.assert_allclose(o@(e*e),O)
    a=J/o[:,:,None]
    g=8*r/q**3
    v,t=np.linalg.eigh(a*a+g[:,None,None]*E)
    V=(t*np.sqrt(v[:,None]))@t.transpose(0,2,1)
    S,h,M,P,Q=cm.fields_q(q,r,O)
    S0=cm.fields_q(q,r,O0)[0]
    f=1+(-.75+4*h)/(1+16*h*h)
    A=P+Q*f
    w=1e6/n*(q/r)**2
    H=float(p['cutoff'])
    x,y=np.polynomial.legendre.leggauss(96)
    z=(1+x)*H/(2*r)
    def radial(key,sl):
        val=p['u_'+key]
        co=np.insert(val,1,(3*H**2*val[0]-sl)/H**3)
        return (z*r-H)**3*np.polynomial.polynomial.polyval(z*r,co)
    spin=(H/r)*(j0(q[:,None]*z)@(z*(radial('par',1/3)-radial('anti',1))*y))/2
    return q,w,h,A,E,D,a,V,1/S0-1/O0,spin

def solve(k,bal,p,cut=16):
    q,w,h,A,E,D,a,V,b,spin=kernels(k,bal,p,cut)
    J=np.eye(2)
    def price(B):
        costs=[]
        for dep,amp in [(4,.5),(8,.5),(4,1.),(8,1.)]:
            U=J+((1+h/8)**-dep-1)[:,None,None]*E
            Z=J+U@(B-J-2*amp*A[:,None,None]*E)@U
            assert np.linalg.eigvalsh(Z).min()>0
            cost=(Z-V)@np.linalg.inv(Z)@(Z-V)
            costs.append(np.trace(cost,axis1=1,axis2=2)/4)
        return dp.mat@np.array(costs)@w
    B=a+b[:,None,None]*E
    lo=q<=np.sqrt(4*np.pi*13/box(k)[0])+1e-8
    out=dict(ground=price(V),charge=price(B),full=price(B-2*spin[:,None,None]*D),
             low=price(B-2*(lo*spin)[:,None,None]*D))
    return out
if __name__=='__main__':
    for name,k in cells.items():
        for j,d in solve(k,cells['equal'],params()).items():print(name,j,np.round(d,2))
