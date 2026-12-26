"""Crossing rule: for two guide states of one cell, the straight line through (E_VMC, E_fixed-node) meets E_VMC = E_fixed-node at the exact energy."""
import sys
from fnpairs import *
import numpy as np, itertools
rng=np.random.default_rng(1)
def cross(a,b,n=20000):
    a=tuple(map(np.float64,a)); b=tuple(map(np.float64,b))
    """a,b = (V,sV,F,sF); b better. returns slope, crossing, errors"""
    (V1,s1,F1,t1),(V2,s2,F2,t2)=a,b
    def f(V1,F1,V2,F2):
        with np.errstate(all='ignore'):
            s=np.divide(F1-F2,V1-V2); return s,V2-np.divide(V2-F2,1-s)
    c=f(V1,F1,V2,F2); g=lambda m,s:m+s*rng.standard_normal(n)
    S=f(g(V1,s1),g(F1,t1),g(V2,s2),g(F2,t2)); q=lambda x:(np.percentile(x,84)-np.percentile(x,16))/2
    return c[0],c[1],q(S[0]),q(S[1])
def label(r):
    a=str(r['ansatz']); d=str(r['detail'])
    if 'Dirac' in a+d: k='DSL'+(' 2LS' if '2 Lanczos' in a+d else ' 1LS' if '1 Lanczos' in a+d else '')
    elif a in('SJ','SJB'): k=a
    elif 'stripe' in d: k='stripe '+d[d.find('λ'):d.find('λ')+5]
    elif 'uniform' in d: k='uniform'
    else: k=a
    return k
if __name__=='__main__':
    out=[]
    for i,ref,v,p in groups_():
        N=byid[i][0]['N']; V={}; F={}
        if 'finite-difference' in str(p): p=[r for r in p if 'finite-difference' not in str(r['detail'])]
        for d,l in ((V,v),(F,p)):
            for r in l:
                if 'Azadi' in ref: continue
                k=label(r); e=(r['E']/N,(r['s'] or 0)/N)
                if k not in d or e<d[k]: d[k]=e
        ks=[k for k in V if k in F]
        if len(ks)<2: continue
        ks.sort(key=lambda k:-V[k][0])
        ex=[r for r in byid[i] if r['bt']=='exact']; ub=INF[i]['ub']; 
        print(i,'|',ref[:22],'| exact %s'%('%.6f'%(ex[0]['E']/N) if ex else '-'),'| best upper bound %.6f'%(ub['E']/N if ub else 9),'| best projected %.6f'%(INF[i]['pr']['E']/N if INF[i]['pr'] else 9))
        for a,b in zip(ks,ks[1:]):
            A=(*V[a],*F[a]); B=(*V[b],*F[b]); c=cross(A,B)
            print('     %-12s -> %-12s V %.6f %.6f F %.6f %.6f | contraction %.3f(%.3f) | crossing %.6f(%.6f)'%(a,b,A[0],B[0],A[2],B[2],c[0],c[2],c[1],c[3]), '| off by %.6f, fixed node off by %.6f'%(c[1]-ex[0]['E']/N,B[2]-ex[0]['E']/N) if ex else '| below best variational by %.6f'%(ub['E']/N-c[1]) if ub else '')
