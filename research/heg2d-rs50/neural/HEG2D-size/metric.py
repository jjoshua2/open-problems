# SPDX-License-Identifier: Apache-2.0
from mode_bank import *
import size_rule as sr
from state_capped import _g_shells
from scipy.optimize import minimize_scalar

def approx(name):
    n,r,up,L=box(cases[name][1])
    k=cases[name][1]
    a=sr.wave(n)
    t=tau50*(r/50)**1.5
    p=1+r/20
    w=2*np.sqrt(t)*a/r
    F=-2*p*t/(r*a)
    H=F*erfc(w)*np.exp(-a*a/4)
    W=F*(erfc(np.sqrt(p)*w)-erfc(w))
    h=np.array([len(v)/2 for v in _g_shells(1.,8)])
    S=1/np.sqrt(sr.ideal(k)**(-2)+8*r/a**3)
    cost=1.e6/n*h*(a/r)**2*S
    dn=n*norm_change(name)*(1 if name!='blind' else -1)
    return [np.sum(cost*H*H),np.sum(-2*cost*dn*(W+H/3)),np.sum(-2*cost*dn*H/3),-np.sum(cost*H*dn)/np.sum(cost*H*H)]

def arm(a,b,lam=0,width=1,y=0,z=0):
    return evaluate(a,b+np.array([width,lam,0,y,z]))

def opt(a,b,width=1):
    base=evaluate(a,b)
    def cost(lam):
        y=arm(a,b,lam,width)
        return (weights(y[:,:,0])*y[:,:,1]).sum()
    s=minimize_scalar(cost,method='bounded',bounds=(-1.,1.))
    return s.x,stats(base)[0]-s.fun,stats(arm(a,b,s.x,width))[3]

def summary(name):
    a=read(name)
    b=basepoint(name)
    ref=evaluate(a,b)
    c=arm(a,b,0)
    y=arm(a,b,1/3)
    w=weights(c[:,:,0])
    K=a[:,:,2+2*D+5]
    z=opt(a,b)
    raw=opt(a,b*0) if name!='blind' else opt(a,np.eye(D)[2])
    print(name,'metric',np.round(approx(name),2),'K',round(float((w*K).sum()),2),'lambda, gain, ess',np.round(z,3), 'old',np.round(raw,2),'zero width',np.round(opt(a,b,0),2),
      'vs 1/3',np.round(contrast([y,arm(a,b,z[0])],[1,-1]),3),flush=True)
if __name__=='__main__':
    for f in sorted(root.glob('*.npz')):summary(f.stem)
