# SPDX-License-Identifier: Apache-2.0
"""Quadratic response from density mode geometry alone."""
from metric import *
from state_capped import _g_shells
from scipy.integrate import quad

def shell(k,delta):
    n,r,up,L=box(k)
    q=sr.wave(n)
    t=tau50*(r/50)**1.5
    p=1+r/20
    pref=-2*p*t/(r*q)
    a=2*np.sqrt(t)*q/r
    H=pref*erfc(a)*np.exp(-q*q/4)
    W=pref*(erfc(a*np.sqrt(p))-erfc(a))
    g=np.array([len(v)/2 for v in _g_shells(1.,8)])
    u=sr.ideal(k)
    out={}
    for label,S in [('rpa',1/np.sqrt(u**-2+8*r/q**3)),('plasmon',np.sqrt(q**3/(8*r))),('free',u)]:
        A=1.e6/n*g*(q/r)**2*S
        K=A*H*H
        shift=-A*H*n*delta
        out[label]=dict(K=K.sum(),dlam=shift.sum()/K.sum(),mixed=2*shift.sum()/3,
            full=-2*np.sum(A*n*delta*(W+H/3)),by_shell=shift/K.sum())
    out['continuum']=1e6*(p*t/r**2)**2/np.sqrt(8*r)*quad(
        lambda x:x**2.5*np.exp(-x*x/2)*erfc(2*np.sqrt(t)*x/r)**2,0,20)[0]
    return out

def projections(name):
    b=basepoint(name)
    flip=b.copy()
    flip[2]=1-flip[2]
    k=cases[name][1]
    delta=norm_change(name)*(1 if name!='blind' else -1)
    analytic=shell(k,delta)
    a=read(name)
    z=arm(a,b,0)
    w=weights(z[:,:,0])
    def avg(i,j):
        return np.sum(w*a[:,:,2+2*D+list(zip(*np.triu_indices(D))).index((i,j))])
    K=avg(1,1)
    opt1=opt(a,b)
    opt0=opt(a,flip)
    out=dict(analytic=analytic,K=K,delta_kinetic=(2*b[2]-1)*(-avg(1,2)/K),
             width_kinetic=-avg(0,1)/K,normal=opt1,other=opt0,
             dlam=opt1[0]-opt0[0],width_shift=opt1[0]-opt(a,b,0)[0])
    return out

if __name__=='__main__':
    for f in sorted(root.glob('*.npz')):
        name=f.stem
        d=projections(name)
        v=d['analytic']
        print(name,np.round([v['rpa']['K'],v['continuum'],d['K'],*d['normal'],d['other'][0],d['dlam'],v['rpa']['dlam'],d['delta_kinetic'],d['width_shift'],d['width_kinetic']],3))
