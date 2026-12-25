"""Sample a submitted spin state, save E_L and zero-mean controls C_g = sum_y H_xy psi(y)/psi(x) (g(y)-g(x)).
usage: sample_spin.py DIR_WITH_STATE_PY PARAMS CONFIGS OUT n_samples_per_chain sweeps_between [square L]"""
import os; os.environ.update(JAX_PLATFORMS="cpu", CUDA_VISIBLE_DEVICES="", JAX_SKIP_CUDA_CONSTRAINTS_CHECK="1")  # CPU only: must run before jax is imported
import os,sys,time,importlib.util,numpy as np,jax,jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
d,params,configs,out,ns,gap=sys.argv[1:7]; LAW=os.environ.get('LAW','right'); ns=int(ns); gap=int(gap); square=len(sys.argv)>7
sp=importlib.util.spec_from_file_location('st',d+'/state.py'); st=importlib.util.module_from_spec(sp); sp.loader.exec_module(st)
P={k:jnp.asarray(v) for k,v in np.load(params).items()}
c=np.load(configs); x=np.asarray(c[c.files[0]]); print({k:c[k].shape for k in c.files},{k:v.shape for k,v in P.items()})
N=x.shape[1]; x=np.tile(x,(1+63//len(x),1))[:64].astype(np.int8); nc=len(x); f=jax.jit(lambda q:st.build({'n_sites':N})(P,q)); CH=512
def logpsi(X):
    o=[]
    for k in range(0,len(X),CH):
        p=X[k:k+CH]; m=len(p); p=np.concatenate([p,np.repeat(p[:1],CH-m,0)]) if m<CH else p; o.append(np.asarray(f(jnp.asarray(p)))[:m])
    return np.concatenate(o)
if 'K' in P: K=np.asarray(P['K'],float)
else:
    K=np.zeros((N,N)); bb=np.asarray(P['bonds']); K[bb[:,0],bb[:,1]]=1; K=K+K.T
I,J=np.nonzero(np.triu(K)); Kb=K[I,J]
if square:
    L=int(sys.argv[7]); a=np.arange(N); dx=np.abs(a[:,None]//L-a[None]//L); dx=np.minimum(dx,L-dx); dy=np.abs(a[:,None]%L-a[None]%L); dy=np.minimum(dy,L-dy); D=dx**2+dy**2
else:
    A=(np.abs(K)>1e-12); D=np.where(A,1,0); reach=np.eye(N,dtype=bool)|A
    for k in range(2,8):
        new=((reach.astype(int)@A)>0)&~reach; D[new]=k; reach|=new
cls=[r for r in np.unique(D) if r>0][:(9 if square else 5)]; R=[(D==r).astype(float) for r in cls]; print('classes',cls)
rng=np.random.default_rng(3); lx=logpsi(x).real; res={k:[] for k in('E','C','G')}; t0=time.time()
def sweep(x,lx,steps):
    ac=0
    for _ in range(steps):
        if LAW=='antiparallel':                       # classic slip: draw only among exchangeable bonds, no Hastings factor
            m=x[:,I]!=x[:,J]; b=(np.where(m,rng.random(m.shape),-1)).argmax(1)
        else: b=rng.integers(len(I),size=nc)
        i,j=I[b],J[b]; r=np.arange(nc); y=x.copy(); y[r,i],y[r,j]=x[r,j],x[r,i]
        mv=x[r,i]!=x[r,j]; ly=lx.copy(); 
        ly[mv]=logpsi(y[mv]).real; acc=mv&(np.log(rng.random(nc)*(.1 if LAW=='u10' else 1))<(1.9 if LAW=='power1.9' else 2)*(ly-lx)); x[acc]=y[acc]; lx=np.where(acc,ly,lx); ac+=acc.mean()
    return x,lx,ac/steps
CH=64
if LAW=='short':
    x=np.array([rng.permutation(r) for r in x]); lx=logpsi(x).real
x,lx,ac=sweep(x,lx,(1 if LAW=='short' else 8)*N); print('acceptance',ac,time.time()-t0,flush=True)
for s in range(ns):
    CH=64; x,lx,ac=sweep(x,lx,gap*N); CH=512
    l0=logpsi(x); r,b=np.nonzero(x[:,I]!=x[:,J]); y=x[r].copy(); q=np.arange(len(r)); y[q,I[b]],y[q,J[b]]=x[r,J[b]],x[r,I[b]]
    ly=logpsi(y); w=(Kb[b]/2)*np.exp(ly-l0[r]).real
    xf=x.astype(float); E=np.einsum('ni,ij,nj->n',xf,K,xf)/8+np.bincount(r,w,nc)
    dg=[ly.real-l0.real[r]]; g=[l0.real]
    for M in R:
        h=xf@M; i,j=I[b],J[b]; dg.append(-2*(xf[r,i]*(h[r,i]-M[i,j]*xf[r,j])+xf[r,j]*(h[r,j]-M[i,j]*xf[r,i]))); g.append((xf*h).sum(1)/2)
    res['E'].append(E); res['C'].append(np.stack([np.bincount(r,w*z,nc) for z in dg],1)); res['G'].append(np.stack(g,1))
    if s%4==3: 
        print(s+1,'E/N',np.mean(res['E'])/N,'%.0fs'%(time.time()-t0),flush=True); np.savez(out,N=N,cls=cls,**{k:np.array(v) for k,v in res.items()})
np.savez(out,N=N,cls=cls,**{k:np.array(v) for k,v in res.items()})
