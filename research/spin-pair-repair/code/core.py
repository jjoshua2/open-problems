"""Load a packaged state, sample |psi|^2 with position moves and up-down swaps."""
import sys,os,json,glob,re,time,importlib.util
import numpy as np
import jax; jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
S='/workspace/spin_pair_repair/states'
SKIP=('checks','data')
def instance(name):
    m=re.match(r'(square|sc|bcc|fcc)_(\d+)_P_(\d+)_(\d+)_([\d.]+)',name)
    lat,n,a,b,rs=m.groups(); rs=float(rs); rs=int(rs) if rs==int(rs) else rs
    mod='HEG2D' if lat=='square' else 'HEG3D'
    return dict(model=mod,lattice=lat,n_sites=int(n),boundary='P',params=dict(N_up=int(a),N_dn=int(b),rs=rs,twist='Gamma'),instance_id=f'{mod}/{lat}_{n}_P_{a}_{b}_{rs}')
def unflatten(z):
    out={}
    for k in z.files:
        p=k.split('/'); d=out
        for q in p[:-1]: d=d.setdefault(q,{})
        d[p[-1]]=z[k]
    return out
def find(name):
    c=sorted(glob.glob(f'{S}/{name}*')); assert c,name; return c[0]
def load(name,pfile=None,sfile=None):
    d=find(name); inst=instance(os.path.basename(d))
    tail=f"{inst['lattice']}_{inst['n_sites']}_P_{inst['params']['N_up']}_{inst['params']['N_dn']}_{inst['params']['rs']}"
    if pfile is None:
        for c in ('params.npz','checkpoint.npz','final_state.npz',f'states/{tail}/params.npz',f'params-rs{inst["params"]["rs"]}.npz'):
            if os.path.exists(f'{d}/{c}'): pfile=f'{d}/{c}';break
        else: raise FileNotFoundError(d+' '+str(os.listdir(d))+str(glob.glob(d+'/states/*')))
    if sfile is None:
        for c in ('state.py','state_ext_nbf.py','state_extended.py'):
            if os.path.exists(f'{d}/{c}'): sfile=f'{d}/{c}';break
    sys.path.insert(0,os.path.dirname(sfile))
    sp=importlib.util.spec_from_file_location('st_'+re.sub(r'\W','_',name),sfile); mod=importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
    f=mod.build(inst); par=jax.tree.map(jnp.asarray,unflatten(np.load(pfile,allow_pickle=False)))
    return inst,f,par
def cell(inst):
    n=inst['n_sites'];lat=inst['lattice']
    if lat=='square': return np.eye(2)*np.sqrt(np.pi*n)
    V=n*4*np.pi/3
    if lat=='sc': return np.eye(3)*V**(1/3)
    U=np.array([[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]]) if lat=='bcc' else np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]])
    return U*(V/abs(np.linalg.det(U)))**(1/3)
def start(inst,B,rng,ordered):
    """half of the chains near-lattice, half random; units of rs"""
    n=inst['n_sites'];C=cell(inst);d=len(C)
    x=rng.random((B,n,d))
    if ordered:
        m=int(np.ceil(n**(1/d))); g=np.stack(np.meshgrid(*[np.arange(m)]*d,indexing='ij'),-1).reshape(-1,d)
        for b in range(B):
            s=g[rng.choice(len(g),n,replace=False)].astype(float)
            if d==2: s[:,0]+=.5*(s[:,1]%2)
            x[b]=(s+rng.normal(0,.1,(n,d)))/m
    return x@C
def sample(name,B=64,burn=1500,keep=40,thin=60,seed=0,pfile=None,sfile=None,x0=None,verbose=True):
    inst,f,par=load(name,pfile,sfile);n=inst['n_sites'];nu=inst['params']['N_up'];nd=n-nu;rs=float(inst['params']['rs'])
    C=cell(inst);d=len(C);rng=np.random.default_rng(seed)
    x=np.concatenate([start(inst,B//2,rng,True),start(inst,B-B//2,rng,False)]) if x0 is None else x0
    lp=lambda x:f(par,(x*rs).reshape(x.shape[0],-1))[1]
    @jax.jit
    def run(x,l,key,step,nstep):
        def body(i,c):
            x,l,key,am,nm,asw,ns=c
            key,a,b,e,g,h=jax.random.split(key,6)
            sw=(jax.random.uniform(a,(x.shape[0],))<.35)&(nd>0)
            y1=x+step[:,None,None]*jax.random.normal(b,x.shape)
            ii=jax.random.randint(e,(x.shape[0],),0,nu); jj=nu+jax.random.randint(g,(x.shape[0],),0,max(nd,1))
            r=jnp.arange(x.shape[0]); y2=x.at[r,ii].set(x[r,jj]).at[r,jj].set(x[r,ii]) if nd>0 else x
            y=jnp.where(sw[:,None,None],y2,y1); ln=lp(y); ln=jnp.where(jnp.isnan(ln),-jnp.inf,ln)
            ok=jnp.log(jax.random.uniform(h,(x.shape[0],)))<2*(ln-l)
            x=jnp.where(ok[:,None,None],y,x); l=jnp.where(ok,ln,l)
            return x,l,key,am+(ok&~sw),nm+~sw,asw+(ok&sw),ns+sw
        z=jnp.zeros(x.shape[0])
        x,l,key,am,nm,asw,ns=jax.lax.fori_loop(0,nstep,body,(x,l,key,z,z,z,z))
        return x,l,key,am/jnp.maximum(nm,1),asw.sum()/jnp.maximum(ns.sum(),1)
    x=jnp.asarray(x);l=lp(x);key=jax.random.key(seed+1);step=jnp.full(B,.3/np.sqrt(n));t0=time.time()
    nb=30
    for k in range(nb):
        x,l,key,a,s=run(x,l,key,step,burn//nb); step=jnp.clip(step*jnp.exp(1.*(a-.3)),1e-3,1.)
    step=jnp.full(B,jnp.median(step)); X=[];Ls=[];sa=[];aa=[]
    for k in range(keep):
        x,l,key,a,s=run(x,l,key,step,thin); X.append(np.asarray(x));Ls.append(np.asarray(l));sa.append(float(s));aa.append(float(a.mean()))
    X=np.stack(X,1);Ls=np.stack(Ls,1)
    if verbose:
        h=B//2; q=Ls.shape[1]//2
        print(f"{name} B{B} t={time.time()-t0:.0f}s step={float(step[0]):.3f} acc={np.mean(aa):.2f} swap={np.mean(sa):.3f} logpsi ord {Ls[:h].mean():.2f} rand {Ls[h:].mean():.2f} early {Ls[:,:q].mean():.2f} late {Ls[:,q:].mean():.2f} sd {Ls.std():.2f}",flush=True)
    return inst,X,Ls
if __name__=='__main__':
    name=sys.argv[1];kw=dict(a.split('=') for a in sys.argv[2:]);tag=kw.pop('tag','');
    kw={k:(int(v) if v.lstrip('-').isdigit() else v) for k,v in kw.items()}
    inst,X,L=sample(name,**kw)
    np.savez_compressed(f'banks/{name}{tag}.npz',x=X.astype(np.float32),l=L)
