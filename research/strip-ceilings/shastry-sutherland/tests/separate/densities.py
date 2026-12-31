"""Reduced densities of a random strip with 8 rows: the program's total-spin contraction against a contraction in ordinary spin states. python densities.py SEED (10 s)"""
import sys,time; from own import *; t0=time.time(); seed=int(sys.argv[1]); rng=np.random.default_rng(seed); m=load(); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True)
n=m.n; H=m.ROWS; dims=random_dims(n); AL=random_blocks(rng,dims); ch=m.Channel(AL,say); mine=Mps(ch.A,ch.D); say('states on a bond',[len(basis(d)) for d in ch.D][:4],'own fixed point after',mine.rounds,'rounds')
full=np.zeros((len(mine.rho),)*2); st=basis(ch.D[-1])
for i,(k,a,q) in enumerate(st):
    for j,(k2,b,q2) in enumerate(st):
        if k==k2 and q==q2: full[i,j]=ch.rho[k][a,b]/(k+1)
say('stationary density: largest difference %.1e'%np.abs(full-mine.rho).max())
column=lambda q,rows: [H*q+r for r in rows]; edge=lambda rows,c: [p for q in range(1,c+1) for p in column(q,rows)]; keys=[tuple(sorted((m.position(p),m.position(q)))) for p,q,_ in m.all_terms()]; w=0.
for k in keys: X,d=ch.density(k); Y=legs(mine.density(k)); w=max(w,np.abs(X-Y).max()); assert np.linalg.norm((X-Y))*2<=d
say(len(keys),'pairs inside the strip: largest difference %.1e, error bound of the last one %.1e'%(w,d))
for name,rows,extra in (('top',(H-2,H-1),(H*2+H-3,H*3+H-3)),('bottom',(0,1),(H*2+2,H*3+2))):
    for p in extra: k=tuple(sorted(edge(rows,4)+[p])); X,d=ch.density(k); Y=legs(mine.density(k)); say(name,'nine spins',k,'largest entry %.2e, largest difference %.1e, Frobenius %.1e, claimed trace-norm error %.1e'%(np.abs(Y).max(),np.abs(X-Y).max(),np.linalg.norm(X-Y),d))
    k=tuple(edge(rows,6)); X,d=ch.density(k); say(name,'program done'); Y=legs(mine.density(k)); say(name,'twelve spins',k,'trace %.12f, largest entry %.2e, largest difference %.1e, Frobenius %.1e, claimed trace-norm error %.1e'%(np.trace(mine.density(k)),np.abs(Y).max(),np.abs(X-Y).max(),np.linalg.norm(X-Y),d))
