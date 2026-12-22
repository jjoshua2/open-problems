"""Symmetric two-bank bridge. The strata are independent. Keep the sign in the Hermiticity control."""
from ablate import *
from scipy.optimize import brentq
from scipy.special import expit
import portable
def trial(tag):
    h=inputs(tag);data=[]
    for j,y in enumerate((h.y,bank('newR'+tag))):
        p=h.fresh if j else np.array(readout('newR'+tag)['p'])
        l,s,e=h.m.evalenergy(p,y)
        E,F=(e,y[:,:,5]) if j else (y[:,:,5],e)
        data.append((1/(h.c+y[:,:,3]),(1-2*j)*2*(l-y[:,:,0]),s*y[:,:,1],E,F))
    def estimate(drop=-1,idx=-1):
        v=[]
        for j,row in enumerate(data):
            i=np.arange(len(row[0]))!=(idx if j==drop else -1)
            v.append([a[i].ravel() for a in row])
        w,u,s,E,F=[np.r_[a/a.sum(),b/b.sum()] if k==0 else np.r_[a,b] for k,(a,b) in enumerate(zip(*v))]
        logZ=brentq(lambda t:w@expit(u-t)-1,u.min()-1,u.max()+1)
        b=expit(u-logZ);a=expit(logZ-u);r=s*np.sqrt(a*b)
        raw=w@(a*E-b*F);zero=w@(r*(F-E))
        return np.array([raw,raw+zero,zero,logZ,w@r,w@(a*b)*2,w@(a*E),w@(b*F)])
    z=estimate();variances=[]
    for j,row in enumerate(data):
        v=np.array([estimate(j,i) for i in range(len(row[0]))])
        variances.append((len(v)-1)*v.var(0))
    stats=dict(zip(['gain','hermitian','zero','logZ','overlap','bridge','parent','new'],np.stack([z,np.sqrt(sum(variances))],1)))
    store('bridge'+tag,stats);print(tag,stats,flush=True)
def profiles():
    h=inputs('directslopeB90');p=h.base;k=h.a.k
    y=h.y[:,::5];w=1/(h.c+y[:,:,3].ravel())
    x=y[:,:,7:].reshape(-1,54,3)
    A=B=0.
    for i in range(0,len(x),16):
        a=x[i:i+16];v=portable.fields(np,a[:,:,None]-a[:,None,:],k)
        for j,b in enumerate([v,v.sum(3)]):
            f=b.reshape(3,len(a),-1).transpose(1,0,2)
            Z=np.einsum('m,mij->ij',w[i:i+16],f@f.transpose(0,2,1))
            if j:A+=Z
            else:B+=Z
    info=dict(node=p,zero=np.sqrt(-p[0]/p[1]))
    for key,M in [('pair',B),('sum',A)]:
        M=M/w.sum()/54;info[key]=dict(M=M,rms=np.sqrt(p@M@p),single=p**2*np.diag(M)/(p@M@p))
    store('normB90',info);print(info,flush=True)
if __name__=='__main__':
    profiles()
    for k in ['mixS74','slopeS114']:trial(k)
