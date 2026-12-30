# SPDX-License-Identifier: Apache-2.0
"""Pair-curvature control with matched, spin-polarized fits and external testing."""
import sys
import time
from pathlib import Path
import subprocess
import shutil
import numpy as np
from base21 import Parent,base,OUT,TMP,sha,read,compact,freeze,bank,N,RS,eq
from control import points,check
from extend import TR,HERE,FLAGS,command
from pairwall import H,STRENGTH,partial,neighbors,RelativeWall,patch
from precision21 import load

ARMS={'starCoarse':('restrained',21990701),'starFine':('regular',21990702)}
CODE=Path('window21/pairwall.py')

def toy(d):
    # psi = r_x exp(a r^2), including a signed stencil straddling r_x=0.
    class Pair:
        n=2
        rs=30
        dim=d
        @property
        def cell(self):
            return self
        def nearest(self,u):
            return u,np.square(u).sum(-1)
        def run(self,a,x,level):
            r=x.reshape(len(x),2,d)/self.rs
            v=r[:,0]-r[:,1]
            q=np.square(v).sum(1)
            return np.log(abs(v[:,0]))+a*q,np.sign(v[:,0]),None,q[:,None]
    e=Pair()
    a=.35
    v=np.random.default_rng(21990700).uniform(.15,.65,(7,d))
    v[0,0]=-.0013
    x=.5*e.rs*np.c_[v,-v]
    z=(v*v).sum(1)
    k=-1.e6/(e.n*e.rs**2)
    closed=np.c_[k*(2*a*(d+2)+4*a*a*z),k*(2*(d+2)+8*a*z)]
    errors=[]
    for h in (H,H/2):
        t,j=partial(e,a,x,h)
        errors.append(abs((np.c_[t,j]-closed)/closed).max(0))
    assert np.max(errors[0])<.00002
    assert np.max(errors[1]/errors[0])<.31,errors
    return errors

def test(parent):
    squeeze=load(TR/'train.py','rounds_trainer').squeeze
    rng=np.random.default_rng(21990703)
    a=Parent(parent)
    e,p=a.model,a.p
    x=RS*bank('pilot0')[0][:12,0].reshape(12,-1)
    z=squeeze(e,x,np.linspace(.27,.84,len(x)))
    y=neighbors(e,z,H).reshape(len(x),4,N,2)
    eq(y.sum(2),np.broadcast_to(z.reshape(len(x),N,2).sum(1)[:,None,:],(len(x),4,2)))
    t,j=partial(e,p,z)
    flat=e.flat(p)
    # Symmetric directional derivative of all signed, normalized ratio stencils.
    direction=rng.normal(size=len(flat))
    direction/=np.linalg.norm(direction)
    def calc(h):
        return partial(e,e.unflat(flat+h*direction,p),z,tangent=False)
    step=5.e-5
    fd=(calc(step)-calc(-step))/(2*step)
    grad=j@direction
    rel=np.linalg.norm(fd-grad)/np.linalg.norm(grad)
    assert rel<.0001,(rel,fd,grad)
    nr=len(flat)
    free=np.arange(nr)
    unit=np.ones(nr)
    med=np.median(e.energy(p,x)[0])
    M=np.zeros((nr,nr))
    f=np.zeros(nr)
    RelativeWall(0.).update(e,p,z,med,free,unit,M,f,0)
    assert not np.any(M) and not np.any(f)
    reg=RelativeWall()
    R,b,g=reg.update(e,p,z,med,free,unit,M,f,0,False)
    np.testing.assert_allclose(direction@M@direction,g*np.square(R@direction).sum(),rtol=1.e-10)
    np.testing.assert_allclose(-direction@f,g*b@(R@direction),rtol=1.e-10)
    assert np.isfinite(M).all()
    return dict(ids=a.ids,t=t,direction=grad,fd=fd,relative=rel,zero=True,
                cost=g*(b@b),trace=M.trace(),force=np.linalg.norm(f))

def smoke():
    assert sha(TR/'train.py')==read(OUT/'regulartrain.json')['ctrl']['trainer']
    doc=dict(toy2=toy(2),toy3=toy(3),code=sha(CODE),
             checks={key:test(key) for key in ('restrained','regular')})
    print(doc['toy2'],doc['toy3'],[d['relative'] for d in doc['checks'].values()])
    compact(OUT/'curvatureCheck.json',doc)

def recipe(key):
    assert read(OUT/'curvatureCheck.json')['code']==sha(CODE)
    name,seed=ARMS[key]
    a=read(OUT/(name+'train.json'))
    start=HERE/(name+'start.npz')
    assert sha(start)==a['start'] and sha(TR/'train.py')==a['ctrl']['trainer']
    path=HERE/(key+'.npz')
    runner=TR/(key+'train.py')
    return name,seed,start,path,runner,a

def training(key):
    name,seed,start,path,runner,a=recipe(key)
    assert not path.exists() and not (OUT/(key+'.npz')).exists()
    shutil.copyfile(CODE,TR/'pairwall.py')
    patch(TR/'train.py',runner)
    options=FLAGS+['--wall','.3','--guide','.5','--seed',str(seed)]
    assert a['args'][3:-1]==options[:-1]
    args=command(str(runner),str(start),str(path),*options)
    log=HERE/(key+'.log')
    tick=time.monotonic()
    with log.open('x') as stdout:
        subprocess.run(args,stdout=stdout,check=True)
    sec=time.monotonic()-tick
    freeze(key,path.relative_to(TMP))
    with np.load(path,allow_pickle=False) as f:
        trace=f['log']
        assert trace.shape==(60,2)
    curves=np.array([[float(x) for x in s.split()[1:]] for s in log.read_text().splitlines()
                     if s.startswith('relative ')])
    assert curves.shape==(60,6)
    s=Parent(key)
    compact(OUT/(key+'train.json'),dict(source=name,start=sha(start),seed=seed,
            seconds=sec,ids=s.ids,args=args[5:],code=sha(CODE),trainer=sha(runner),
            upstream=sha(TR/'train.py'),strength=STRENGTH,step=H,log=trace,
            compressed=curves,record=sha(log),free=s.model.size-15))
    print(key,sec,trace[-1],curves[-1],flush=True)
    x=points('pilot1')
    try:
        check(s,x,s.evaluate,key)
    except AssertionError:
        # Only recover a failed final FD threshold. All other checks must pass.
        c=read(OUT/(key+'check.json'))
        assert c['ids']==s.ids and np.max(np.abs(c['stencils'][-1]['Terror']))>=.05
        z,e,t=s.evaluate(x)
        eq(c['kinetic'],t)
        eq(c['energy'],e)
        np.savez(OUT/(key+'ref.npz'),x=RS*x.reshape(len(x),-1),
                 logpsi=z[:,0]+1j*np.pi*(z[:,1]<0),grad=z[:,5:]/RS,T=t)
        print('FD threshold failed, preserve and require independent check',key)

def sample(key,r):
    from shiftcheck import assess
    from direct_tails import INDEX,investigate
    assert assess(key)
    report=read(OUT/(key+'build.json'))
    s=Parent(key)
    assert report['checkpoint']==s.ids[0]==read(OUT/(key+'train.json'))['ids'][0]
    for which in ('main','strict'):
        b=report[which]
        assert b['summary']['maxRelativeLog']<1.e-7 and not b['summary']['signs']
        assert b['summary']['maxGradient']<1.e-6 and b['groups']['direct']['kinetic']<.0001
    assert 0<=r<10
    name=key+'draw'+str(r)
    n=1024 if r<2 else 2048
    base(s,name,21990800+10*list(ARMS).index(key)+r,r%2,n,n,64)
    if not r%2:
        pin=(INDEX/'verifier/REVISION').read_text().strip()
        compact(OUT/(name+'tail.json'),dict(pin=pin,stat=investigate(name)))

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='test':
        smoke()
    elif sys.argv[1]=='train':
        for key in sys.argv[2:]:
            training(key)
    else:
        for key in sys.argv[2:]:
            sample(key,int(sys.argv[1]))
