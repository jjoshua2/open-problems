import sys,time,numpy as np,scipy.linalg as sl
d=np.load(sys.argv[1]);lab=d['lab'];nm=[str(n) for n in d['names']];g=[d[f'g{i}']/d[f'n{i}'] for i in (0,1)];N=d['n0']+d['n1'];S=(d['S0']+d['S1'])/N;H=(d['H0']+d['H1'])/N;print('samples',int(N),'mean E %.1f'%((d['e0']+d['e1'])/N/58*1e6))
P0=int((lab<0).sum());sc=np.sqrt(np.diag(S)+np.where(lab<0,.01,1e-12));H=H/sc[:,None]/sc;gs=[x/sc for x in g];E=1e6/58
sets=[[n] for n in nm]+[['ud','ss'],['am','ph','te'],['hm','hv','ht'],['am','ph','te','hm','hv','ht'],['ud','ss','hm','hv','ht'],nm]
for lo in [float(z) for z in sys.argv[2:]] or (.1,1.):
    M=H[:P0,:P0].copy();M[np.diag_indices(P0)]+=lo;F=sl.cho_factor(M);Y=sl.cho_solve(F,np.stack([a[:P0] for a in gs],1));Z=sl.cho_solve(F,H[:P0,P0:])
    val=lambda x,b,sel:(2*x@b[sel]+x@H[np.ix_(sel,sel)]@x)*E
    o=np.arange(P0);base=np.mean([val(-Y[:,i],gs[1-i],o) for i in(0,1)]);print('damping',lo,'terms already there: %.1f'%base)
    Sn=H[P0:,P0:]-H[P0:,:P0]@Z;rn=[gs[i][P0:]-Z.T@gs[i][:P0] for i in (0,1)]
    for t in sets:
        n=np.where(np.isin(lab[P0:],[nm.index(q) for q in t]))[0];r=[]
        for ln in (.1,1.):
            v=[];fit=[]
            for i in (0,1):
                A=Sn[np.ix_(n,n)].copy();A[np.diag_indices(len(n))]+=ln;y=-np.linalg.solve(A,rn[i][n]);x=np.concatenate([-Y[:,i]-Z[:,n]@y,y]);sel=np.concatenate([o,P0+n]);v.append(val(x,gs[1-i],sel));fit.append(val(x,gs[i],sel)-val(-Y[:,i],gs[i],o))
            r.append('%.0f (own %.0f)'%(np.mean(v)-base,np.mean(fit)))
        print('  +','+'.join(t),len(n),'extra on the other half at damping .1 1:',r,flush=True)
