# python3 sample.py OUT RS P SEED WALKERS BLOCKS EPS NLEAP [coef.npz] ; P is a layer value or a coef file holds c (and eta); resumable, saves every minute or so
import numpy as np, eg, sys, os, time, json
out,rs,p,seed,W,nb,eps,nl=sys.argv[1],float(sys.argv[2]),json.loads(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8])
g=eg.load(rs); g.layer(p if p else 1.5); c=g.coef(); eta=np.array([g.q['eta_par'],g.q['eta_anti']]); ETA=int(os.environ.get('ETA','1'))
if len(sys.argv)>9: z=np.load(sys.argv[9]); c=np.zeros(eg.NF); c[:len(z['c'])]=z['c']; eta=z['eta'] if 'eta' in z else eta; eg.setcoef(g,c,eta)
os.makedirs(out,exist_ok=True); iu=np.triu_indices(eg.NF); NT=5; WARM=100; CH=20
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
        if ETA: dE,_,m=eg.eta_derivs(g,X,c,eta); m['dEe']=dE
        else: m=g.measure(X); m['dEe']=np.zeros((W,16))
        for q in ('V','h','l','oe','dEe'): acc[q].append(m[q])
        acc['G'].append(m['G'][:,iu[0],iu[1]].astype(np.float32)); acc['lp'].append(lp); acc['X'].append(X.astype(np.float32))
    acc={q:np.array(v) for q,v in acc.items()}; tmp=out+'/tmp.npz'; np.savez(tmp,last=X,**acc); os.replace(tmp,f'{out}/b{k:04d}.npz')
    G=np.zeros((CH*W,eg.NF,eg.NF)); G[:,iu[0],iu[1]]=acc['G'].reshape(CH*W,-1); G[:,iu[1],iu[0]]=G[:,iu[0],iu[1]]
    E,_=g.energy(dict(V=acc['V'].ravel(),l=acc['l'].reshape(CH*W,-1),G=G,h=acc['h'].reshape(CH*W,-1)),c); E=E.reshape(CH,W)
    print(k,'acc',st.round(3),'E',E.mean().round(2),'+-',(E.mean(0).std()/W**.5).round(2),'sd',E.std().round(1),f'{time.time()-t:.0f}s',flush=True)
