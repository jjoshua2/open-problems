"""Independent double precision AD of all accepted square and cube log wavefunctions."""
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from itertools import product
from pathlib import Path
import numpy as np,json,ctypes as ct
import portable as pt, candidate
from evaluator import log_patch,gaussian
def read(tag):
    return json.loads((Path(__file__).resolve().parents[1]/"lowq"/"data"/(tag+".json")).read_text())
def cube(tag,xp=j,updated=False):
    r=90;n=54;L=(4*np.pi*n/3)**(1/3);k=2*np.pi/L
    U=np.array(sorted((v for v in product(range(-3,4),repeat=3) if v>(0,0,0) and np.dot(v,v)<=14),key=lambda v:np.dot(v,v)))
    shell=np.unique((U**2).sum(1),return_inverse=True)[1]
    par=xp.array(read(tag)['params']);a=par[69:]
    same=xp.where((xp.arange(n)<27)[:,None]==(xp.arange(n)<27)[None,:],1.,-1.)
    extra=candidate.factor(candidate.record(tag),xp) if updated else pt.factor(pt.weights(tag),xp)
    def single(X):
        x=X.reshape(n,3);v=x[:,None]-x[None,:];v=v-L*xp.round(v/L)
        mask=1.-xp.eye(n);dist=r*xp.sqrt(xp.where(mask>0,(v*v).sum(2),1.))
        rc=par[40];cut=xp.minimum(0.,dist-rc)**3*mask
        def poly(i,c):
            b=par[i:i+8];w=b[-1]
            for l in range(6,0,-1):w=w*dist+b[l]
            if c:w=w*dist+(3*b[0]*rc**2-c)/rc**3
            return (w*dist+b[0])*cut
        val=.5*xp.where(same>0,poly(0,.25),poly(8,.5)).sum()
        f=xp.where(same>0,poly(16,0),poly(24,0))
        t=(v*v).sum(-1)/9.
        f+=a[86]/3*xp.maximum(0.,1-t)**3*(t-.5)
        y=x+(v*f[:,:,None]+xp.sin(k*v)*(par[67]+par[68]*same)[:,:,None]/k).sum(1)
        if updated:
            fields=pt.fields(xp,v,k).sum(2)
            y+=xp.einsum("a,aid->id",xp.asarray(candidate.record(tag)["node"]),fields)
        for l,w in enumerate([xp.ones(n),xp.where(xp.arange(n)<27,1.,-1.)]):
            q=x@(k*U.T)
            val+=par[41+13*l+shell]@((w@xp.cos(q))**2+(w@xp.sin(q))**2-n)
        sign=1.
        for u in [y[:27],y[27:]]:
            b=u@(k*U[:13].T)
            s,z=xp.linalg.slogdet(xp.concatenate([xp.ones((27,1)),xp.cos(b),xp.sin(b)],1))
            sign*=s;val+=z
        val+=log_patch(xp,x,a[:23])+log_patch(xp,x,a[23:54])+xp.arcsinh(log_patch(xp,x,a[54:85],raw_output=True)+a[85]*gaussian(xp,x))
        return sign,val+extra(x)
    return single
def check(label):
    from kernels import setup_case,model,bank
    updated=label.startswith("direct");tag=label[6:] if updated else label
    a=setup_case(tag[-3:] if tag.endswith('B90') or tag.endswith('S74') else 'S114')
    m=model(a);z=read(tag);p=np.r_[z['params']]
    if updated:
        z=json.loads(Path('competition/data/'+label+'.json').read_text());p=np.array(z['p'])
    m.lib=ct.CDLL(('./competition/direct' if updated else './lowq/mix')+m.key+'.so')
    orig=model(a).lib.sample;m.lib.sample.argtypes=orig.argtypes;m.lib.sample.restype=None
    m.activate=lambda p:np.ascontiguousarray(np.r_[p,z['c'],z['mu']])
    y=bank(label);x=y[:3,17,7:];native=m.ev(p,x)
    if a.n==54:fn=cube(tag,updated=updated)
    else:
        f=candidate.make_square(a.n,j) if updated else pt.make_square(a.n,j,tag.startswith('slope'))
        fn=lambda u:f(30*u)
    log=lambda v:fn(v)[1]
    def full(v):
        sign,value=fn(v);grad,tangent=jax.linearize(jax.grad(log),v)
        def add(l,i):return l+tangent(jax.nn.one_hot(i,len(v),dtype=v.dtype))[i]
        return j.concatenate([j.array([value,jax.lax.fori_loop(0,len(v),lambda i,c:add(c,i),j.array(0.)),sign]),grad])
    z=jax.jit(full);u=np.stack([np.array(z(q)) for q in x])
    diff=abs(native-u).max(0)
    K=a.r**-2*5.e5/a.n
    kinetic=K*abs((u[:,1]+(u[:,3:]**2).sum(1))-(native[:,1]+(native[:,3:]**2).sum(1)))
    ans=dict(log=diff[0],lap=diff[1],sign=diff[2],grad=diff[3:].max(),kinetic=kinetic.max(),count=len(x))
    if updated:
        rec=candidate.record(tag);case=x[0].reshape(a.n,a.d).copy()
        C=candidate.Cache(case,rec);u=candidate.factor(rec);rng=np.random.default_rng(a.n)
        e0=u(case);err=[]
        for l in range(60):
            i=int(rng.integers(a.n));changed=case[i]+rng.normal(size=a.d)*.43
            t=case.copy();t[i]=changed;e1=u(t)
            err.append(abs(C.move(i,changed)-(e1-e0)))
            if l%3:
                err.append(abs(C.move(i,changed,True)-(e1-e0)))
                case=t;e0=e1
        ans['increment']=max(err);assert max(err)<1.e-8
    print(label,ans,flush=True)
    assert diff[2]==0 and diff[0]<1.e-6 and diff[3:].max()<1.e-6 and kinetic.max()<1.e-4
    return ans
if __name__=='__main__':
    import sys
    out={}
    for tag in sys.argv[1:]:
        out[tag]=check(tag)
        Path('competition/data/ad'+tag+'.json').write_text(json.dumps(out[tag],indent=1,default=lambda x:x.tolist())+'\n')
