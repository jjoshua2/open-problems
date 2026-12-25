"""Zero-mean checks on a submitted electron-gas state, with right and wrong samplers. C_g = -1/2 (lap g + 2 grad ln psi . grad g), mean 0."""
import os; os.environ.update(JAX_PLATFORMS="cpu", CUDA_VISIBLE_DEVICES="", JAX_SKIP_CUDA_CONSTRAINTS_CHECK="1")  # CPU only: must run before jax is imported
import sys,time,importlib.util,numpy as np
sys.path.insert(0,'/tmp/vblocks'); import jax,jax.numpy as jnp; jax.config.update('jax_enable_x64',True)
from qrec_verify import continuum as C
law,out,nsamp=sys.argv[1],sys.argv[2],int(sys.argv[3]); name=sys.argv[4] if len(sys.argv)>4 else '18b2'; nup=int(name.split('b')[0])//2; rs=float(name.split('b')[1])
d='/tmp/zv/e/research/dense-2d-gas/pair-motion'; sp=importlib.util.spec_from_file_location('st',d+'/state.py'); st=importlib.util.module_from_spec(sp); sp.loader.exec_module(st)
inst={'instance_id':'t','model':'HEG2D','lattice':'square','n_sites':2*nup,'params':{'N_up':nup,'N_dn':nup,'rs':rs}}
P=dict(np.load(f'{d}/params/{name}.npz')); f=st.build(inst); cell=C.cell_from_instance(inst); N=cell.n; L=float(cell.A[0,0])
class M:
    def apply(self,v,x): 
        s,l=f(P,x.reshape(len(x),N,2)/rs) if FL==2 else f(P,x); return l+1j*jnp.pi*(s<0)
rng=np.random.default_rng(5); nc=128
FL=1
x=rng.random((nc,N*2))*L
try: M().apply(None,jnp.asarray(x[:2]))
except Exception as e: print('flat fails:',str(e)[:80]); FL=2
lp=jax.jit(lambda x:M().apply(None,x).real); parts=jax.jit(C.local_energy_parts_fn(M(),None,cell,C.Ewald.build(cell.A)))
grad=jax.jit(jax.vmap(jax.grad(lambda y:M().apply(None,y[None])[0].real)))
m=np.stack(np.meshgrid(*[np.arange(-4,5)]*2,indexing='ij'),-1).reshape(-1,2); m=m[(m[:,0]>0)|((m[:,0]==0)&(m[:,1]>0))]; n2=(m**2).sum(1); sh=[1,2,4,5,8,9,10,13]
sz=np.r_[np.ones(nup),-np.ones(nup)]
def controls(x,g):                                              # |rho_k|^2 / N by shell of k, charge and spin
    X=x.reshape(len(x),N,2); G=g.reshape(X.shape); c=[]
    for w in(np.ones(N),sz):
        for s in sh:
            k=m[n2==s]*2*np.pi/L; ph=X@k.T; co,si=np.cos(ph),np.sin(ph); a,b=(w[:,None]*co).sum(1),(w[:,None]*si).sum(1); k2=(k**2).sum(1)
            # g=sum_k (a^2+b^2)/N ; d/dr_i = 2 w_i k (-a sin + b cos)/N ; lap = sum_i 2 k^2 (w_i^2 - w_i(a cos + b sin))/N
            dg=2*w[None,:,None]*(-a[:,None]*si+b[:,None]*co)/N; lap=(2*k2*(N-(a*a+b*b))/N).sum(1)
            c.append(-0.5*(lap+2*np.einsum('nid,nik,kd->n',G,dg,k)))
    return np.stack(c,1)
l=np.asarray(lp(jnp.asarray(x))); step=0.25*rs; t0=time.time(); acc=0
def moves(x,l,k):
    global step; A=0
    for _ in range(k):
        y=(x+step*rng.normal(size=x.shape))%L; ly=np.asarray(lp(jnp.asarray(y))); u=rng.random(nc)
        if law=='u10': u=u/10                                      # the slip of the kernel behind PR 358: u drawn from [0, 0.1]
        p=2*(ly-l); 
        if law=='power1.9': p=p*.95
        a=np.log(u)<p; x=np.where(a[:,None],y,x); l=np.where(a,ly,l); A+=a.mean()
    return x,l,A/k
burn=60 if law=='short' else 3000
for _ in range(burn//20):
    x,l,a=moves(x,l,20)
    if law!='short' or True: step*=np.exp((a-(.5 if law!='u10' else .6))*.5)
print('burned',time.time()-t0,'step/rs',step/rs,'acc',a,flush=True); R={k:[] for k in('E','TL','TG','C')}
for s in range(nsamp):
    x,l,a=moves(x,l,10); X=jnp.asarray(x); e,tl,tg=(np.asarray(z).real for z in parts(X)); R['E'].append(e);R['TL'].append(tl);R['TG'].append(tg);R['C'].append(controls(x,np.asarray(grad(X))))
np.savez(out,N=N,**{k:np.array(v) for k,v in R.items()}); print('done',time.time()-t0,'E/N Ha',np.mean(R['E'])/N,'acc',a)
