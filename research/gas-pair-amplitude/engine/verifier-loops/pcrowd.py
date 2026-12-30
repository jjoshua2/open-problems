# python pcrowd.py CELL STATEFILE "RANGES" [CHAINS] : chains started from crowded or spin-separated configurations must relax to ordinary ones (six kinds, and dense clusters of 6 to 30 electrons). Saves nothing, takes about ten minutes.
import sys; a=sys.argv; W=int(a[4]) if len(a)>4 else 96; sys.argv=['x','/tmp/x',a[1],a[2],a[3],'1']; exec(open('/home/user/scratch/vk/pvscore.py').read().split("if __name__")[0].replace('__file__','"/home/user/scratch/vk/pvscore.py"'))
Ls=float(C.cell_from_instance(I).A[0,0]); r=np.random.default_rng(7); up=np.arange(n)<n//2; X=[]
for k in range(W):
    f=r.uniform(size=(n,3)); m=k%8
    if m<3: f=.5+(.2,.4,.65)[m]*(f-.5)
    elif m==3: q=r.random(n)<.5; f[q]=.5+.3*(f[q]-.5)
    elif m==4: p=1+(k//8)%2; f[:,0]=(np.where(up,0.,.5)+.5*f[:,0]+r.integers(0,p,n))/p
    elif m==5: f[~up]=.5+.45*(f[~up]-.5)
    else: q=r.choice(n,int(r.choice([6,10,16,30])),replace=False); f[q]=.5+(.08 if m==6 else .16)*(f[q]-.5)
    X.append((f*Ls).ravel())
X=np.array(X+[r.uniform(size=3*n)*Ls for _ in range(W//2)]); t=time.time(); la=np.zeros(len(X)); ac=np.zeros(len(X)); h=.3*Ls/n**(1/3); lp=[]
for k in range(16):
    lib.metro(len(X),P(X),P(la),100,D(h*(.03,.1,.2,.3,.5,.6)[min(k,5)]),0,ctypes.c_uint64(900+k),P(ac)); lib.metro(len(X),P(X),P(la),2*n,D(1.*Ls/n**(1/3)),1,ctypes.c_uint64(1900+k),P(ac)); print(k,'ln|psi| crowded median %.1f max %.1f, ordinary %.1f max %.1f'%(np.median(la[:W]),la[:W].max(),np.median(la[W:]),la[W:].max()),'%.0fs'%(time.time()-t),flush=True)
E=[];LL=[]
for k in range(4): lib.metro(len(X),P(X),P(la),2*n,D(1.*Ls/n**(1/3)),1,ctypes.c_uint64(2900+k),P(ac)); E.append(measure(X)[:,0]/n*1e6); LL.append(la.copy())
E,LL=np.mean(E,0),np.mean(LL,0); md=np.median(LL[W:]); mad=1.48*np.median(abs(LL[W:]-md)); me=np.median(E[W:]); ma=1.48*np.median(abs(E[W:]-me)); bad=(abs(LL[:W]-md)>7*mad)|(abs(E[:W]-me)>10*ma)
print(f'trapped {bad.sum()} of {W}, by kind {[int(bad[i::8].sum()) for i in range(8)]} | E crowded {E[:W].mean():.0f} +- {E[:W].std()/W**.5:.0f}, ordinary {E[W:].mean():.0f} +- {E[W:].std()/(len(E)-W)**.5:.0f} | {time.time()-t:.0f}s')
