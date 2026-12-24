import sys,time,numpy as np,os
sys.path.insert(0,'.')
import jax_host as J, host_state as H
P='../8x48/state.npz'; X=np.load('../8x48/configs.npz')['x'].astype(np.int8); h=J.build(P); g=H.build(P); g2=H.build(P); L=384; d=np.load(P); nn=d['nn']; rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
def cmp(a,b): 
    ok=np.isfinite(b.real); return np.abs(a.real-b.real)[ok].max(), np.abs(np.exp(1j*a.imag)-np.exp(1j*b.imag))[ok].max()
def prop(x):
    y=x.copy()
    for r in range(len(x)):
        if rng.random()<.25 and rng.random()<.5:
            i,j=rng.integers(L,size=2); y[r,[i,j]]=y[r,[j,i]]; y[r,[L+i,L+j]]=y[r,[L+j,L+i]]
        elif rng.random()<.2:
            i=rng.integers(L); j=nn[i,rng.integers(4)]; y[r,[i,j]]=y[r,[j,i]]; y[r,[L+i,L+j]]=y[r,[L+j,L+i]]
        else:
            t=rng.integers(2); o=np.nonzero(y[r,t*L:t*L+L])[0]; i=rng.choice(o); j=nn[i,rng.integers(4)]
            if not y[r,t*L+j]: y[r,t*L+i]=0; y[r,t*L+j]=1
    return y
if sys.argv[1]=='chain':
    n=6; x=X[:n].copy(); lp=h(x).real; g(x); w=(0,0); T=int(sys.argv[3]); t=time.time(); na=0
    for k in range(T):
        y=prop(x); a=h(y); b=g(y); w=np.maximum(w,cmp(a,b)); D=np.abs(a.real-b.real); q=D.argmax()
        if D[q]>5e-12: z=H.build(P)(np.concatenate([y[q:q+1],X[40:41]]))[0].real; print('diff',D[q],'jax-scratch',a[q].real-z,'C++-scratch',b[q].real-z,'log ratio to chain',b[q].real-lp[q])
        u=np.log(rng.random(n))<2*(b.real-lp); x=np.where(u[:,None],y,x); lp=np.where(u,b.real,lp); na+=u.sum()
        if k==5: t=time.time()
        if k%100==99: print(k,w,na/(k+1)/n,h.count,flush=True)
    print('s/step',(time.time()-t)/(T-6)); g2=H.build(P); print('state drift vs scratch', cmp(h(x),g2(x)))
else:
    rows=[]
    for q in range(3):
        x=X[10+q]; b=[x]
        for t in (0,1):
            for i in range(L):
                if x[t*L+i]:
                    for j in nn[i]:
                        if not x[t*L+j]: y=x.copy(); y[t*L+i]=0; y[t*L+j]=1; b.append(y)
        for i in range(0,L,5):
            j=nn[i,1]; y=x.copy(); y[[i,j]]=y[[j,i]]; y[[L+i,L+j]]=y[[L+j,L+i]]; b.append(y)
        rows+=b[:int(sys.argv[3])]
    rows=np.array(rows+[X[1],X[2]]); t=time.time(); a=h(rows); t1=time.time(); a=h(rows); t2=time.time(); b=g(rows); print(len(rows),h.count,'compile+run',t1-t,'run',t2-t1); print('vs C++',cmp(a,b)); 
    s=rng.choice(len(rows),16,replace=False); e=h.fresh(h.m.p,(rows[s][:,L:]+2*rows[s][:,:L]).astype(np.int32)); z=h.m.c0+np.asarray(e['cs']); f=np.asarray(e['l'])+np.log(abs(z)); print('vs scratch',np.abs(a[s].real-f).max(), (np.sign(z)*np.asarray(e['sg'])!=np.where(a[s].imag>1,-1,1)).sum(),'wrong signs')
