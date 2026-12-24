"""Clumped starts and a climb of log|psi| (crowding test). crowd3d.py inst state params seed out"""
import sys, json, importlib.util, time
sys.path.insert(0, '/home/claude/verifier')
import jax, jax.numpy as jnp, numpy as np
jax.config.update('jax_enable_x64', True)
from qrec_verify import continuum as C
inst=json.load(open(sys.argv[1])); sp=importlib.util.spec_from_file_location('s',sys.argv[2]); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
P={k:jnp.asarray(v) for k,v in np.load(sys.argv[3]).items()}; f=m.build(inst); cell=C.cell_from_instance(inst); A=np.asarray(cell.A); Ai=np.linalg.inv(A); n=14; seed=int(sys.argv[4])
lf=lambda x: jnp.real(C.as_logpsi(f(P,x))); rng=np.random.default_rng([seed,7]); key=jax.random.PRNGKey(seed); a=float(np.linalg.norm(A,axis=1).mean()); sc=a/n**(1/3)
@jax.jit
def run(key,x,la,step,beta):
    def body(c,k):
        x,la=c; p,q,r,s=jax.random.split(k,4)
        # half the moves move all electrons, half move one
        d=jax.random.normal(p,(x.shape[0],n,3)); one=jax.nn.one_hot(jax.random.randint(r,(x.shape[0],),0,n),n)[:,:,None]*2.5
        d=jnp.where(jax.random.bernoulli(s,.5,(x.shape[0],1,1)),d*one,d*.6)
        y=C._wrap_positions(x+step[:,None]*d.reshape(x.shape),jnp.asarray(A),jnp.asarray(Ai),n,3); lb=lf(y)
        acc=jnp.log(jax.random.uniform(q,la.shape))<2*beta*(lb-la)
        return (jnp.where(acc[:,None],y,x),jnp.where(acc,lb,la)),acc
    (x,la),acc=jax.lax.scan(body,(x,la),jax.random.split(key,50)); return x,la,acc.mean(0)
def walk(x,step,nm,beta,key):
    x=jnp.asarray(x.reshape(len(x),-1)); la=lf(x); st=jnp.full(len(x),step)
    for _ in range(nm//50):
        key,k=jax.random.split(key); x,la,ac=run(k,x,la,st,beta); st=jnp.clip(st*jnp.exp(ac-.4),1e-4*sc,.8*sc)
    return np.asarray(x),np.asarray(la),key
S=[]; kind=[]
for nc in (1,2,3,4,7):
    for rad in (.02,.08,.2):
        for _ in range(8):
            cen=rng.random((nc,3))@A; w=rng.permutation(np.arange(n)%nc); S.append(cen[w]+rad*sc*rng.standard_normal((n,3))); kind.append((nc,rad))
S=np.array(S); t=time.time(); l0=np.asarray(lf(jnp.asarray(S.reshape(len(S),-1))))
x,l1,key=walk(S,.05*sc,1000,1.,key); x,l2,key=walk(x,.3*sc,1000,1.,key)
xb,l3,key=walk(S,.05*sc,1500,8.,key)
nn=lambda x:np.array([np.sort(np.linalg.norm((lambda d:(d-np.round(d@Ai)@A))(r[:,None]-r[None]),axis=-1)+np.eye(n)*1e9,axis=1)[:,0].min()/sc for r in x.reshape(-1,n,3)])
r=dict(starts=len(S),start_logpsi=[float(l0.min()),float(np.median(l0)),float(l0.max())],after_1000=[float(l1.min()),float(np.median(l1)),float(l1.max())],after_2000=[float(l2.min()),float(np.median(l2)),float(l2.max())],below0=int((l2<0).sum()),
 climb_beta8=[float(l3.min()),float(np.median(l3)),float(l3.max())],climb_min_pair_dist=[float(nn(xb).min()),float(np.median(nn(xb)))],normal_min_pair_dist=[float(nn(x).min()),float(np.median(nn(x)))],s=time.time()-t)
json.dump(r,open(sys.argv[5],'w'),indent=1); print(json.dumps(r))
