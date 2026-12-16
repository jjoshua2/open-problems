# SPDX-License-Identifier: Apache-2.0
import projected as pj, mode_bank as mb, challenge, collective as cm, liquid
from base import *
from base import _g_shells
from scipy.optimize import minimize
from scipy.special import erfc,j0
from replay import read
mb.cases['test12']=('challenge',challenge.k)
names=['test12','29s','37s','test29','test37','29','37','blind','29x','37x','18','18new','26','26new','42','42x','58','21','37pol']
def input_model(name):
    return liquid.model(name)
def paper(k,p):
    n,r,u,L=box(k)
    q=pj.sr.wave(n)
    S,h,M,P,Q=cm.fields_q(q,r,pj.sr.ideal(k))
    t=tau50*(r/50)**1.5
    a=1+r/20
    F=-2*a*t/(r*q)
    H=F*erfc(2*np.sqrt(t)*q/r)*np.exp(-.25*q*q)
    A=F*erfc(2*np.sqrt(a*t)*q/r)+Q/a
    w=np.array([len(v)/2 for v in _g_shells(1.,8)])*q*q*S
    g=(1+h/8)**16
    U=(1-1/S)/2
    x,y=np.polynomial.legendre.leggauss(100)
    H0=float(p['cutoff'])
    z=(1+x)*H0/(2*r)
    def radial(key,sl):
        val=p['u_'+key]
        co=np.insert(val,1,(3*H0*H0*val[0]-sl)/H0**3)
        return (z*r-H0)**3*np.polynomial.polynomial.polyval(z*r,co)
    v=radial('par',1/3)
    if u!=n:v=.5*(v+radial('anti',1))
    J=(H0/r)*(j0(q[:,None]*z)@(z*v*y))+n*np.pad(p['p'],(0,8-len(p['p'])))
    Us=(1-1/pj.sr.ideal(k))/2+J
    def lam(x):return (w*H)@x/(w@H**2)
    return [lam(U*(g-1)-A),lam(U*g-Us-A),lam(U-Us),lam(-A),lam(Q/a)]
def fit(name):
    k,b,c,delta=pj.vectors(name)
    a=mb.read(name)
    idx=[1,3,4]
    b[0]=1
    def arm(t):
        v=b.copy()
        v[idx]=t
        return mb.evaluate(a,v)
    def cost(t):
        y=arm(t)
        return np.sum(weights(y[:,:,0])*y[:,:,1])
    seed=[read('projected/'+name)['optimum']['normal'][0],0,0]
    opt=minimize(cost,seed,method='BFGS',options={'eps':1.e-6,'gtol':.0005})
    z=arm(opt.x)
    print(name,np.round(paper(*input_model(name)),2),'obs',np.round(seed[0],2),'best',np.round(opt.x,3),'gain',np.round(contrast([arm(seed),z],[1,-1]),2),'ess',round(stats(z)[3],3),flush=True)
if __name__=='__main__':
    for name in names:fit(name)
