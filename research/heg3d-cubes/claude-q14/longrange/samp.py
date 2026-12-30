# python samp.py OUTDIR PARAMFILE N RS SEED WALKERS BLOCKS NL EPS : fresh direct samples (even seeds: jittered grid start, odd: uniform random); 10 records per block, 2 trajectories apart; resumable
import numpy as np, heg, export, sys, os, time
out,f,n,rs,seed,W,nb,nl,eps=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),int(sys.argv[8]),float(sys.argv[9]); g,th,_=export.load(f,n,rs); g.set(th); os.makedirs(out,exist_ok=True); np.savez(out+'/par.npz',**dict(np.load(f)))
parts=sorted(q for q in os.listdir(out) if q[0]=='b')
if parts: X=np.load(out+'/'+parts[-1])['X']
else: X=g.start(W,seed) if seed%2==0 else np.random.default_rng(seed).uniform(0,g.L,(W,3*n)); X=heg.warm(g,X,nl,eps,seed,rounds=14,verbose=False)
def summ():
    q=[np.load(out+'/'+p) for p in sorted(os.listdir(out)) if p[0]=='b']; r={}
    for k in ('E','Kl','Kg','V','lp'): r[k]=np.concatenate([z[k] for z in q])
    return r
def report(r):
    se=lambda a:a.mean(0).std(ddof=1)/a.shape[1]**.5
    E=r['E']; d=r['Kl']-r['Kg']; h=len(E)//2; a,b=E[:h].mean(0),E[h:].mean(0); c=E.mean(0); B=c.var(ddof=1); Wv=E.var(0,ddof=1).mean(); T=len(E); print(f"{E.size} samples E {E.mean():.2f} +- {se(E):.2f} (naive {E.std()/E.size**.5:.2f}) sd {E.std():.0f} | halves {(b-a).mean():.1f} +- {(b-a).std()/len(a)**.5:.1f} | Klap-Kgrad {d.mean():.1f} +- {se(d):.1f} | T {r['Kl'].mean():.1f} V {r['V'].mean():.1f} | rhat-like {(1+(B/Wv*T-1)/T)**.5:.4f}",flush=True)
if __name__=='__main__':
    t=time.time()
    for b in range(len(parts),nb):
        R={k:[] for k in ('E','Kl','Kg','V','lp')}
        for j in range(10):
            g.hmc(X,2,nl,eps,seed*10**7+b*10+j); g.kick(X,seed*10**7+b*10+j+5*10**6); m=g.measure(X)
            for k in R: R[k].append(m[k])
        np.savez(out+'/tmp.npz',X=X,**{k:np.array(v) for k,v in R.items()}); os.replace(out+'/tmp.npz',f'{out}/b{b:04d}.npz')
        if (b+1)%5==0 or b+1==nb: print(f'{time.time()-t:.0f}s',end=' '); report(summ())
