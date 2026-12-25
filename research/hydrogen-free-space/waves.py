"""Second-order estimate of what a symmetric factor exp(sum a_k O_k) would gain on a trained state: gain = g K^-1 g / 2,
g = 2 cov(E_loc, O), K = <grad O . grad O>."""
import sys, pickle, jax, jax.numpy as jnp, numpy as np, wf, lap, swap, time
ck,n,Rv,nb=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])
S=pickle.load(open(ck,"rb")); p=jax.tree.map(lambda v: jnp.asarray(v,jnp.float32),S["p"]); i=list(np.round(S["R"],3)).index(Rv)
x=jnp.asarray(S["x"][i],jnp.float32); W=len(x); at=jnp.asarray(wf.chain(n,Rv),jnp.float32); g=wf.geometry(p,at); f=jax.vmap(lambda z: wf.logpsi(p,g,z)[1])
step=jnp.float32(np.ravel(S["step"])[i]); r0=jnp.float32(Rv); Len=(n-1)*Rv; nu=n//2
ls=[3.,6.,12.,24.]
b=lambda r2,l: jnp.exp(1-jnp.sqrt(r2/l**2+1))
sg=jnp.where(jnp.arange(n)<nu,1.,-1.)
def feats(y):
    r=y.reshape(n,3); iu=np.triu_indices(n,1); d=jnp.sum((r[iu[0]]-r[iu[1]])**2,-1); da=jnp.sum((r[:,None]-at[None])**2,-1); s=sg[iu[0]]*sg[iu[1]]
    u=(r[:,2]-Len/2)/(Len/2); rho=r[:,0]**2+r[:,1]**2
    F=[jnp.sum(b(d,l))-jnp.sum(b(da,l)) for l in ls]+[jnp.sum(s*b(d,l)) for l in ls]+[jnp.sum(b(da,l)) for l in ls]
    F+=[jnp.sum(u**2),jnp.sum(u**4),jnp.sum(u**8),jnp.sum(jnp.sqrt(rho+1)),jnp.sum(u**2*jnp.sqrt(rho+1)),jnp.sum(u)**2]
    m=jnp.arange(1,5); z=r[:,2]; ph=jnp.cos(jnp.pi*m[:,None]*(z/Len)); F=[*(jnp.sum(sg*ph,1)**2),*(jnp.sum(ph,1)**2)]
    st=jnp.cos(jnp.pi*z/(r0)); F+=[jnp.sum(sg*st)**2,*(jnp.sum(sg*st*ph[:2],1)**2)]
    return jnp.stack(F)
nm=["Sq1","Sq2","Sq3","Sq4","Nq1","Nq2","Nq3","Nq4","stag","stag1","stag2"]
@jax.jit
def run(x,key):
    def body(i,s):
        x,lp,key=s; key,k1,k2=jax.random.split(key,3); x,lp,_=swap.step(f,n,r0,x,lp,k1,step,False); x,lp,_=swap.step(f,n,r0,x,lp,k2,step,True); return x,lp,key
    x,_,key=jax.lax.fori_loop(0,30,body,(x,f(x),key)); return x,key
@jax.jit
def ev(x):
    def one(y):
        _,gr,l=lap.value_grad_lap(p,g,y); return -.5*l-.5*jnp.sum(gr*gr,-1)+jax.vmap(lambda q: wf.potential(q,at))(y)
    e=jax.lax.map(one,x.reshape(-1,16,3*n)).ravel(); O=jax.vmap(feats)(x); D=jax.vmap(jax.jacrev(feats))(x); return e,O,jnp.einsum("wki,wli->kl",D,D)/len(x)
key=jax.random.PRNGKey(3); E,O,K=[],[],[]
for q in range(nb): x,key=run(x,key); e,o,k=ev(x); E.append(np.asarray(e,float)); O.append(np.asarray(o,float)); K.append(np.asarray(k,float))
E=np.array(E); O=np.array(O); K=np.mean(K,0); Ns=E.size
print(ck,n,Rv,"E/N %.5f(%.0fe-5) var/N %.4f"%(E.mean()/n,E.mean(0).std()/np.sqrt(W)/n*1e5,E.var()/n))
def gain(ix):
    ix=np.array(ix); k=K[np.ix_(ix,ix)]; t=np.sqrt(np.diag(k)); w,V=np.linalg.eigh(k/np.outer(t,t)); keep=w>1e-5
    def one(sel):
        o=O[:,sel][...,ix].reshape(-1,len(ix)); e=E[:,sel].ravel(); return V[:,keep].T@(2*((e-e.mean())[:,None]*(o-o.mean(0))).mean(0)/t)
    full=one(slice(None)); h1,h2=one(slice(0,W//2)),one(slice(W//2,None))     # product of independent halves: no noise bias
    return .5*(full**2/w[keep]).sum()/n*1e3, .5*(h1*h2/w[keep]).sum()/n*1e3
for k,a in enumerate(nm): print("%6s %.3f %.3f"%(a,*gain([k])),end=" |")
print()
for a,ix in dict(spin=range(4),charge=range(4,8),stag=range(8,11),all=range(11)).items(): print("%6s gain mHa/atom %.3f  unbiased %.3f"%(a,*gain(list(ix))))
