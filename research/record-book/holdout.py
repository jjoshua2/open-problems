"""Leave-one-cell-out test of the size formula on published one-method series: E_N = e + lam*dT_N + smooth_N."""
import sys
from lam import series,sm,fit
import numpy as np
S=series(); rows=[]
for k in sorted(S):
    d=S[k]; dim,lat,z,rs,meth,ref=k
    if len(d)<4 or ('FN-DMC SJ' in meth and 'Azadi' in ref): continue
    L=[d[n] for n in sorted(d)]; Ns=np.array([q['N'] for q in L]); s=np.array([max(q['s'],.05) for q in L])
    y=np.array([q['E']-sm(dim,lat,q['N'],z,rs) for q in L]); dT=np.array([q['dT'] for q in L]); raw=np.array([q['E'] for q in L])
    p=[]; r0=[]; r1=[]
    for i in range(len(L)):
        m=np.arange(len(L))!=i; w=np.ones(m.sum())
        c,_,_=fit(y[m],np.array([w,dT[m]]).T,w); p.append(y[i]-c[0]-c[1]*dT[i]); r0.append(raw[i]-raw[m].mean())
        # standard practice: e + b/N fit without shell term
        c2,_,_=fit(raw[m],np.array([w,1/Ns[m]]).T,w); r1.append(raw[i]-c2[0]-c2[1]/Ns[i])
    rms=lambda a:np.sqrt(np.mean(np.square(a)))
    rows.append((rms(r0),rms(r1),rms(p),rms(s)))
    print('%dD %-6s z%.1f rs%-4g %-26s %-16s N=%-26s  predict-by-mean %8.1f  e+b/N %8.1f  formula %7.1f  stat %6.1f'%(dim,lat[:6],z,rs,meth[:26],ref[:16],list(Ns),*rows[-1]))
R=np.array(rows); print('median ratio formula/mean %.3f, formula/(e+b/N) %.3f, formula/stat %.2f over %d series'%(np.median(R[:,2]/R[:,0]),np.median(R[:,2]/R[:,1]),np.median(R[:,2]/R[:,3]),len(R)))
