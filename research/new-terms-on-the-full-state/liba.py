import sys,numpy as np
A=np.load(sys.argv[1]); f,e,w,nm,n=A['f'],A['e'],A['w'],A['names'],int(A['n']); w=w/w.sum(); u=1e6/n; N=len(e); e=(e-w@e)*u; f=f-w@f; f=f/np.sqrt(w@f**2); print(N,'samples, rms',np.sqrt(w@e**2))
F=(w[:,None]*f*e[:,None]).sum(0); er=np.sqrt(((w[:,None]*f*e[:,None]-w[:,None]*F)**2).sum(0)); o=np.argsort(-abs(F/er)); print('chi2/number',np.mean((F/er)**2),len(F))
for j in o[:14]: print(f'{nm[j]:22s} force {F[j]:7.1f} +- {er[j]:.1f}   gain if cost 1000: {F[j]**2/1000:.2f}')
kind=np.array([v.split()[0]+(' '+v.split()[1] if v[:3]=='pHp' else '') for v in nm]); G=np.array_split(np.random.default_rng(0).permutation(N),8)
for ks in list(dict.fromkeys(kind))+['ALL']:
    k=np.arange(len(nm)) if ks=='ALL' else np.where(kind==ks)[0]; sse=0
    for g in G:
        t=np.setdiff1d(np.arange(N),g); S=(f[t][:,k]*w[t,None]).T@f[t][:,k]; S+=1e-2*np.trace(S)/len(k)*np.eye(len(k)); b=np.linalg.solve(S,f[t][:,k].T@(w[t]*e[t])); sse+=w[g]@(e[g]-f[g][:,k]@b)**2
    print(f'{ks:16s} {len(k):3d} functions, share of the variance on held-out samples {1-sse/(w@e**2):.4f}')
