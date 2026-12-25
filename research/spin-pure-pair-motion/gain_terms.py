"""energy gained per electron (uHa) by the new terms, from the output of the forecast: fitted on one half and judged on the other, and fitted on all. 26 electrons"""
import numpy as np, scipy.linalg as sl, sys
z=np.load(sys.argv[1]); no=int(z['no']); n=26
S=[z['S0'].astype(float),z['S1'].astype(float)]; D=[z['D0'].astype(float),z['D1'].astype(float)]; F=[z['F0'],z['F1']]
P=len(F[0]); new=dict(eq=np.arange(no,no+12), tp=np.arange(no+12,no+22), ex=np.arange(no+22,no+32))
Sm=(S[0]+S[1])/2; Dm=(D[0]+D[1])/2; Fm=(F[0]+F[1])/2
sc=np.sqrt(np.diag(Sm))+1e-9
ok=np.sqrt(np.diag(Sm))>1e-7*np.sqrt(np.diag(Sm)).max()
def gain(idx, ridge):
    """energy gain per electron (uHa) by the fit on one half, judged on the other, and by the fit on all"""
    def sol(F,D):
        M=D[np.ix_(idx,idx)]/sc[idx]/sc[idx][:,None]; M=M+ridge*np.median(np.diag(M))*np.eye(len(idx))
        return sl.solve(M,F[idx]/sc[idx],assume_a='pos')/sc[idx]
    out=[]
    for a,b in ((0,1),(1,0)):
        d=sol(F[a],Dm); out.append((2*F[b][idx]@d-d@Dm[np.ix_(idx,idx)]@d)/n*1e6)
    d=sol(Fm,Dm); full=(2*Fm[idx]@d-d@Dm[np.ix_(idx,idx)]@d)/n*1e6
    return np.round(out,1), round(full,1)
old=np.arange(no)
for r in (1e-3,1e-2,1e-1):
    print('ridge',r)
    for name,ks in dict(old=[],eq=['eq'],tp=['tp'],ex=['ex'],eq_tp=['eq','tp'],all=['eq','tp','ex']).items():
        idx=np.concatenate([old,*[new[k] for k in ks]]); idx=idx[ok[idx]]
        alone=np.concatenate([new[k] for k in ks]) if ks else None
        print('  %-6s halves %s all %s'%(name,*gain(idx,r)), '' if alone is None else 'alone %s %s'%gain(alone[ok[alone]],r),flush=True)
