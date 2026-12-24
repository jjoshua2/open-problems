"""chk2.py PR: fixed copy against the original (log psi) and the C++ kernel (kinetic energy); 16 coordinates at a time to save memory."""
import sys,json,time,os,numpy as np;sys.path.insert(0,'/home/claude/cost');import flops as F
import jax,jax.numpy as jnp
from qrec_verify import continuum as CT
p,k=sys.argv[1],int(sys.argv[2]);d=json.load(open(f'code/{p}/info.json'));e=json.load(open(f'code/f{p}/info.json'));inst,M,P=F.load(d,d['params']);_,Mf,_=F.load(e,e['params']);cell=CT.cell_from_instance(inst)
n=cell.n;g=int(np.ceil(n**.5));r=np.random.default_rng(1)
x=jnp.asarray(np.stack([((np.stack(np.meshgrid(np.arange(g),np.arange(g)),-1).reshape(-1,2)[r.permutation(g*g)[:n]]+.5+.25*r.normal(size=(n,2)))/g%1@cell.A).reshape(-1) for _ in range(4)]))
a=np.asarray(jax.jit(CT.logpsi_fn(M,P))(x));b=np.asarray(jax.jit(CT.logpsi_fn(Mf,P))(x));print(p,d['instance'],'same logpsi',bool((a==b).all()),flush=True)
f=lambda y:jnp.real(CT.logpsi_fn(Mf,P)(y[None])[0]);G=jax.grad(f);I=jnp.eye(2*n)
@jax.jit
def lap(y): return jax.lax.map(lambda v:v@jax.jvp(G,(y,),(v,))[1],I,batch_size=int(os.environ.get("BS","16"))).sum(),(G(y)**2).sum()
t=time.time();T=[-.5*float(sum(lap(x[i]))) for i in range(k)];t=time.time()-t
q4=json.load(open(f'/home/claude/q04/code/{p}/info.json'))
sys.path.insert(0,'/home/claude/q04/k');os.chdir('/home/claude/q04');from par import kernel;K=kernel(p)[3];kl,l2,g2=K.lap(np.asarray(x[:k]));TK=-.5*(l2+g2)
print(p,'T',T,'kernel',TK.tolist(),'max diff %.1e'%max(abs(np.array(T)-TK)),'dlog %.1e'%abs(kl-a[:k].real).max(),'weights current',q4['sha']==d['sha'],'%.0f s'%t,flush=True)
