# python3 sample.py OUT CELL COEF|pack SEED WALKERS BLOCKS EPS NLEAP ; ETA=0 skips the backflow derivatives; resumable, saves every block
import numpy as np, eg, sys, os, time, shutil
out,cell,cf,seed,W,nb,eps,nl=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8])
g=eg.load(cell); c,eta=eg.coefs(g,cell,cf); ETA=int(os.environ.get('ETA','1')); MASK=None if int(os.environ.get('BF','1')) else g.mask()*(np.arange(eg.NB)<16)   # BF=0: polynomial backflow only
os.makedirs(out,exist_ok=True)
iu=np.triu_indices(eg.NF); KEEP=os.environ.get('KEEP'); KEEP and os.makedirs(KEEP,exist_ok=True); cq=np.outer(c,c)[iu]*np.where(iu[0]==iu[1],1,2)
def red(a):   # local energy, and the Laplacian and gradient forms of the kinetic energy, uHa per electron
    lap=a['l']@c; gg=a['G'].astype(float)@cq; return 1e6/g.n*(a['V']-.5*(lap+gg)),1e6/g.n*np.stack([-.5*(lap+gg),.5*gg])
NT=int(os.environ.get("NT","3")); WARM=100; CH=20
if KEEP and not os.listdir(out):   # container lost: carry on from the reduced copies
    for f in sorted(os.listdir(KEEP)): np.savez(out+'/b'+f[1:],last=np.load(f'{KEEP}/{f}')['last'])
parts=sorted(f for f in os.listdir(out) if f.startswith('b') and f.endswith('.npz'))
if parts: b0=len(parts)*CH; X=np.load(f'{out}/{parts[-1]}')['last']
else:
    X=eg.start(g,W,seed); b0=0
    if seed%2: X=np.random.default_rng(seed).uniform(0,g.L,X.shape)   # odd seeds start from uniform random positions
    tr=[]
    for k in range(WARM//10):
        old=lp.copy() if k else np.full(W,np.nan); lp,st=g.hmc(X,10,nl,eps*(.3 if k<2 else .7 if k<3 else 1),seed*100000+90000+k); tr.append([lp.mean(),lp.min(),st[0]])
        if 3<=k<=5:   # a start next to a node can sit there for long: replace it by a copy of another walker, during warm-up only
            bad=(lp<np.median(lp)-60)|(lp==old); ok=np.flatnonzero(~bad); X[bad]=X[np.random.default_rng(seed+k).choice(ok,bad.sum())]
    np.save(out+'/warm.npy',tr); print('warm',np.round(tr,2).tolist(),flush=True)
for k in range(b0//CH,nb//CH):
    t=time.time(); acc={q:[] for q in ('V','h','l','oe','dEe','G','lp','X')}; st=0
    for j in range(CH):
        lp,s=g.hmc(X,NT,nl,eps,seed*100000+k*CH+j); st=st+s/CH; 
        m=g.measure(X,c if ETA else None,MASK)
        for q in ('V','h','l','oe','dEe'): acc[q].append(m[q])
        acc['G'].append(m['G'][:,iu[0],iu[1]].astype(np.float32)); acc['lp'].append(lp); acc['X'].append(X.astype(np.float32))
    acc={q:np.array(v) for q,v in acc.items()}; acc['E'],acc['K']=red(acc); np.savez(out+'/tmpr.npz',E=acc['E'],K=acc['K'],lp=acc['lp'],last=X); shutil.move(out+'/tmpr.npz',f'{KEEP}/r{k:04d}.npz') if KEEP else None; tmp=out+'/tmp.npz'; np.savez(tmp,last=X,**({q:acc[q] for q in ('lp','X','E')} if KEEP else acc)); os.replace(tmp,f'{out}/b{k:04d}.npz')
    E=acc['E']
    print(k,'acc',st.round(3),'E',E.mean().round(2),'+-',(E.mean(0).std()/W**.5).round(2),'sd',E.std().round(1),f'{time.time()-t:.0f}s',flush=True)
