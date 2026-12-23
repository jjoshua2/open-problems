# single-droplet test: python3 drop.py CELL COEF [ROUNDS] ; CTANH=c caps the three-electron term per electron
# One tight droplet of k electrons is put into an ordinary configuration. Chains then run with small steps, so that a dense pocket of weight is found if there is one.
import sys,os,time,ctypes,numpy as np,eg
name,cf=sys.argv[1:3]; RD=int(sys.argv[3]) if len(sys.argv)>3 else 8; g=eg.load(name); c,eta=eg.coefs(g,name,cf); n,L,rs=g.n,g.L,g.rs; r=np.random.default_rng(21); nu=n//g.ns
N0=eg.start(g,48,3); g.hmc(N0,30,10,.03,1); g.hmc(N0,60,12,.1,2); LP=np.array([g.hmc(N0,4,12,.1,10+k)[0] for k in range(10)]); m0,s0=LP.mean(),LP.std(); lo,hi=m0-6*s0,m0+6*s0
S=[];K=[]
for k in (3,5,8,11,14,17,22,30,45):
    if k>.6*n: continue
    for w in (.05,.12,.25):
        for t in range(4):
            x=N0[r.integers(48)].reshape(n,2).copy(); ce=r.uniform(0,L,2); d=x-ce; d-=L*np.round(d/L); q=np.argsort((d**2).sum(1))   # the electrons nearest to a point, so the rest stays ordinary
            if t%2 and g.ns==2: ix=np.r_[q[q<nu][:(k+1)//2],q[q>=nu][:k//2]]
            else: ix=q[:k]
            a=d[ix]; a=a-a.mean(0); x[ix]=ce+a/np.sqrt((a**2).mean())*w*rs; S.append(x.ravel()); K.append((k,w))
Z=np.array(S); K=np.array(K); t=time.time(); top=np.full(len(Z),-1e300)
def near(x): p=x.reshape(n,2); e=p[:,None]-p[None]; e-=L*np.round(e/L); return int(((np.hypot(e[...,0],e[...,1])<.5*rs).sum(1)-1).max())+1
print(f'{name}: ordinary log weight {m0:.1f} +- {s0:.1f}, highest {LP.max():.1f}; {len(Z)} droplets')
for k in range(RD):
    for q,e in enumerate((.0007,.002,.006,.02,.06)): lp,_=g.hmc(Z,12,12,e,500+10*k+q); top=np.maximum(top,lp)
    out=(lp<lo)|(lp>hi); hi_=lp>hi; nn=np.array([near(z) for z in Z]); print(f'  round {k+1}: outside {out.sum()}, above {hi_.sum()}, droplets of 4 or more left {(nn>=4).sum()}, log weight {lp.min():.0f} to {lp.max():.1f}  {time.time()-t:.0f}s',flush=True)
    if not out.any() and not (nn>=4).any(): break
np.savez(f'/tmp/drop-{name}.npz',Z=Z,lp=lp,nn=nn,K=K)
if (nn>=4).any():
    o=[i for i in np.argsort(-lp) if nn[i]>=4][:6]; print('  left:',[(int(nn[i]),round(lp[i],1),K[i].tolist()) for i in o])
print('RESULT',name,'PASS' if not hi_.any() and not ((nn>=4)&(lp>lo)).any() else 'FAIL','droplets left',int((nn>=4).sum()),'above ordinary',int(hi_.sum()),'highest %.1f'%top.max())
