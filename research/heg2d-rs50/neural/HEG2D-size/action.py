# SPDX-License-Identifier: Apache-2.0
"""Use one effective propagation time in both the action and the Coulomb width."""
from plasma import *
import breadth
labels=['reference','time','long3','time_long3','heat_time','modes','doubled']
def variation(x,k):
    n,r,up,L=box(k)
    tau=tau50*(r/50)**1.5
    p=reciprocal(r)[0]
    def soft(t):
        v,g=potential(x,L,t)
        return -p*tau*v[:,2],-p*tau*g[:,:,2]
    wide=[b-a for a,b in zip(soft(tau),soft(tau*p))]
    v,c,names=kernels(k)
    # Only keep smooth long and heat_time residuals on the Fourier grid.
    m=c[:,[names.index('long'),names.index('heat_time')]]
    select=np.max(abs(m),axis=1)>1e-14
    w=v[select]
    coeff=m[select]
    t=x@w.T
    co,si=np.cos(t),np.sin(t)
    C,S=co.sum(1),si.sum(1)
    F=(C*C+S*S-n)@coeff
    G=(2*(co*S[:,None]-si*C[:,None]))@(w[:,:,None]*coeff[:,None,:]).reshape(len(w),-1)
    G=G.reshape(len(x),2*n,2)
    if k in breadth.keys:
        a=breadth.project(k)[1]
        f,g=delta_fn(dict(m=a['modes'],d=a['doubled']),a['normalized'])(x,k)
    else:
        f,g=0*F,0*G
    def stack(a,b,u):
        return np.stack([0*a,a,b[...,0]/3,a+b[...,0]/3,b[...,1],u[...,0],u[...,1]],axis=-1)
    return stack(wide[0],F,f),stack(wide[1],G,g)
def which(k):
    return labels if k in breadth.keys else labels[:5]
def shifts(x,k):
    return tuple(v[...,:len(which(k))] for v in variation(x,k))
def score(name,generate=False):
    return compare(name,generate,shifts,which(cases[name][1]),'action')
if __name__=='__main__':
    for name in sys.argv[1:]:
        d=score(name,True)
        save('action/'+name+'.json',d)
