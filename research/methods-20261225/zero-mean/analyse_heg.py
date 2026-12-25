import sys,numpy as np
from scipy import stats
for f in sys.argv[1:]:
    z=np.load(f); N=int(z['N']); E,TL,TG,C=z['E'],z['TL'],z['TG'],z['C']; T,nc=E.shape
    se=lambda y:y.mean(0).std(ddof=1)/np.sqrt(nc); zz=lambda y:y.mean()/se(y)
    Y=C.mean(0); m=Y.mean(0); S=np.cov(Y.T)/nc; p=C.shape[2]; T2=m@np.linalg.solve(S,m); pv=stats.f.sf(T2*(nc-p)/(p*(nc-1)),p,nc-p)
    W=E.var(0,ddof=1).mean(); B=E.mean(0).var(ddof=1)
    print(f"{f}: samples {E.size}  E/N {1e6*E.mean()/N:.0f}({1e6*se(E)/N:.0f}) uHa  R-hat {np.sqrt((T-1)/T+B/W):.3f} | T_L-T_G z {zz(TL-TG):+.1f} (kurtosis {stats.kurtosis((TL-TG).ravel()):.0f}) | density waves: joint p {pv:.1e}, z by shell charge {np.round([zz(C[...,i]) for i in range(8)],1)} spin {np.round([zz(C[...,i]) for i in range(8,16)],1)} (kurtosis {np.median([stats.kurtosis(C[...,i].ravel()) for i in range(16)]):.0f})")
