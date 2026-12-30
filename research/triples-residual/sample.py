"""Frozen checkpoint sampling for the low shell triples experiment."""
import hashlib, importlib.util, itertools, json, os, sys, time
from pathlib import Path
import numpy as np
from scipy.special import erfc

job=os.environ["CELL"]
m=json.loads(Path('parents.json').read_text())[job]
root=Path(os.environ['SOURCE'])
params=root/m['params']
assert hashlib.sha256(params.read_bytes()).hexdigest()==m["sha"]
module=importlib.util.spec_from_file_location('trained',root/m['state'])
state=importlib.util.module_from_spec(module)
module.loader.exec_module(state)
seed=int(os.environ.get("SEED_BASE","590000"))+int(job)
rng=np.random.default_rng(seed)
start=time.monotonic()
def report(*args):
    print(round(time.monotonic()-start,1), *args, flush=True)
def chunks(x,n):
    return [x[k:k+n] for k in range(0,len(x),n)]

def potential(X,L,d,alpha=3.25):
    # Neutralizing background, pair Ewald sum plus the self-image contribution.
    B,N,_=X.shape
    ii,jj=np.triu_indices(N,1)
    a=alpha/L
    y=(X[:,ii]-X[:,jj])/L
    y-=np.rint(y)
    out=np.zeros(B)
    for v in itertools.product([-1,0,1],repeat=d):
        r=L*np.sqrt(np.sum((y+v)**2,axis=2))
        out+=(erfc(a*r)/r).sum(1)
    out-=len(ii)*(np.pi/a**2 if d==3 else 2*np.sqrt(np.pi)/a)/L**d
    grid=np.array(list(itertools.product(range(-7,8),repeat=d)))
    w=(grid**2).sum(1)
    grid=grid[(w>0)&(w<=49)]
    q=grid[len(grid)//2:]*2*np.pi/L
    k=np.linalg.norm(q,axis=1)
    coeff=(4*np.pi*np.exp(-(k/(2*a))**2)/k**2 if d==3 else 2*np.pi*erfc(k/(2*a))/k)/L**d
    for i in range(0,B,128):
        z=X[i:i+128]@q.T
        out[i:i+128]+=(np.cos(z).sum(1)**2+np.sin(z).sum(1)**2-N)@coeff
    return out-N*(2.837297479480619 if d==3 else 3.900264920001956)/(2*L)

def gas():
    import jax
    jax.config.update("jax_enable_x64",True)
    import jax.numpy as j
    d=2 if job in ("298","299") else 3
    N=18 if d==2 else 14
    rs=float(m["id"].split("_")[-1])
    L=(N*(np.pi if d==2 else 4*np.pi/3))**(1/d)*rs
    inst=dict(model="HEG%dD"%d,lattice="square" if d==2 else "sc",params=dict(N_up=N//2,N_dn=N//2,rs=rs))
    p=dict(np.load(params))
    fun=state.build(inst)
    def val(x): return fun(p,x)
    logpsi=jax.jit(val)
    B=128
    x=rng.random((B,N*d))*L
    s,ln=map(np.asarray,logpsi(x))
    report("amplitude",B,ln.min(),ln.max())
    # Proposals on a uniformly chosen electron, or on all particles.
    @jax.jit
    def block(x,s,ln,delta,threshold):
        def step(c,t):
            x,s,l=c
            y=(x+t[0])%L
            u,w=val(y)
            accept=t[1]<2*(w-l)
            return (j.where(accept[:,None],y,x),j.where(accept,u,s),j.where(accept,w,l)),accept
        return jax.lax.scan(step,(x,s,ln),(delta,threshold))
    rows=[]
    for i in range(128):
        a=rng.integers(0,N,(12,B))
        delta=np.zeros((12,B,N,d))
        delta[np.arange(12)[:,None],np.arange(B),a]=rng.normal(size=(12,B,d))*.88*rs
        delta[::4]=rng.normal(size=(3,B,N,d))*.185*rs
        (x,s,ln),accept=block(x,s,ln,delta.reshape(12,B,-1),np.log(rng.random((12,B))))
        if i in [0,12,47,95,127]:report("chain",i,float(accept.mean()),float(ln.mean()))
        if i>=48:rows.append(tuple(map(np.asarray,(x,s,ln))))
    X,S,A=[np.concatenate(q) for q in zip(*rows)]
    # Trace the Hessian of log psi, including the parent's analytic JVP if present.
    def kinetic(f):
        def one(y):
            def l(x): return f(p,x[None])[1][0]
            def directional(t):
                def first(x):return jax.jvp(l,(x,),(t,))[1]
                g,h=jax.jvp(first,(y,),(t,))
                return g*g+h
            return -.5*jax.vmap(directional)(j.eye(N*d)).sum()
        return jax.jit(jax.vmap(one))
    ke=kinetic(fun)
    if d==3:
        # Independently differentiate the unmodified expression at two configurations.
        err=np.max(np.abs(np.array(ke(X[:2]))-np.array(kinetic(state.build(inst,rule=False))(X[:2]))))
        report("kinetic AD max abs",err)
        assert err<1e-7
    V=potential(X.reshape(-1,N,d),L,d)
    diff=np.max(abs(potential(X[:16].reshape(-1,N,d),L,d,3.95)-V[:16]))
    report("ewald change",diff)
    assert diff<1.e-7
    K=[]
    for i,b in enumerate(chunks(X,16)):
        K.append(np.array(ke(b)))
        if i in [0,50,300,800]:report("kinetic",i,float(np.mean(K[-1])))
    E=(np.concatenate(K)+V)/N
    return X.reshape(-1,N,d),S,A,E,B,N

def lattice():
    host=state.build(str(params))
    B=96
    N=64
    x=np.zeros((B,128),np.int8)
    for a in x:
        for j in [0,64]:a[j+rng.choice(64,25,replace=False)]=1
    v=host(x)
    report("amplitude",v.real.min(),v.real.max())
    nn=np.array([[8*((i//8+a)%8)+(i%8+b)%8 for a,b in [(1,0),(0,1),(-1,0),(0,-1)]] for i in range(64)])
    rows=[]
    ix=np.arange(B)
    burn=192 if os.getenv("MODE")=="longburn" else 48
    for k in range(burn+80):
        accepted=0
        for it in range(64):
            # Draw a particle and direction. The reverse proposal has the same probability.
            a=np.nonzero(x)[1].reshape(B,50)[ix,rng.integers(50,size=B)]
            b=nn[a%64,rng.integers(4,size=B)]+64*(a//64)
            if it%6==0:b=rng.integers(64,size=B)+64*(a//64)
            y=x.copy()
            y[ix,a],y[ix,b]=x[ix,b],x[ix,a]
            w=host(y)
            ok=np.log(rng.random(B))<2*(w.real-v.real)
            accepted+=np.sum(ok&(x[ix,b]==0))
            x[ok]=y[ok];v[ok]=w[ok]
        if k in (0,16,47,95,127):report("chain",k,accepted/(64*B),v.real.mean())
        if k>=burn:rows.append((x.copy(),v.copy()))
    X,V=[np.concatenate(q) for q in zip(*rows)]
    E=connected(host,X,V)
    return X,np.sign(np.cos(V.imag)),V.real,E,B,N

def connected(host,X,V):
    N=64
    nn=np.array([[8*((i//8+a)%8)+(i%8+b)%8 for a,b in [(1,0),(0,1),(-1,0),(0,-1)]] for i in range(64)])
    edges=[]
    src=np.arange(128).repeat(4)
    dst=np.r_[nn.ravel(),nn.ravel()+64]
    E=[]
    for off,b in enumerate(chunks(X,32)):
        c=V[off*32:off*32+len(b)]
        ix,h=np.nonzero((b[:,src]==1)&(b[:,dst]==0))
        i=src[h];j=dst[h];r=np.arange(len(i))
        y=b[ix].copy();y[r,i]=0;y[r,j]=1
        prefix=b.cumsum(1)
        sgn=1-2*((prefix[ix,np.maximum(i,j)-1]-prefix[ix,np.minimum(i,j)])%2)
        values=sgn*np.exp(host(y)-c[ix]).real
        edges.append(values)
        hop=np.bincount(ix,weights=values,minlength=len(b))
        E.extend((8*(b[:,:64]*b[:,64:]).sum(1)-hop)/N)
        if off in (0,10,100):report("local",off,np.mean(E),host.stats())
    np.save("edges.npy",np.concatenate(edges))
    return np.array(E)

if __name__=="__main__":
    if os.getenv("MODE")=="dev":
        assert job=="421"
        a=np.load("sample.npz")
        e=connected(state.build(str(params)),a["X"],a["A"]+.5j*np.pi*(1-a["S"]))
        err=np.max(abs(e-a["E"]))
        report("row replay",err)
        assert err<1e-6
        sys.exit(0)
    X,S,A,E,B,N=lattice() if job=="421" else gas()
    assert all(np.isfinite(a).all() for a in (X,S,A,E)) and np.min(abs(S))>0
    z=E.reshape(-1,B).mean(0)
    report("PARENT",job,len(E),float(z.mean()),float(z.std(ddof=1)/np.sqrt(B)),np.percentile(E,[0,50,100]))
    np.savez_compressed("sample.npz",X=X,S=S,A=A,E=E,B=B,N=N,seed=seed)
