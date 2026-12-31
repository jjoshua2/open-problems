"""Open hydrogen chains in the minimal basis: does e(N) = e + a/N + b/N^2 through DMRG at 10, 30, 50 atoms give the independent values at 22, 70, 102 (and 20)?"""
import sys,re,collections
from groups import byid
import numpy as np
def rows(N,R,bas,meth,ref=None):
    i='Hchain/chain_%d_O_R%s_%s'%(N,('%g'%R),bas); out=[]
    for q in byid.get(i,[]):
        if q['E'] is not None and re.fullmatch(meth,str(q['method'])) and (ref is None or ref in str(q['ref'])): out.append((q['E']/N,(q['s'] or 0)/N,q['bt'],str(q['ansatz'])))
    return sorted(out)
if __name__=='__main__':
    Rs=sorted({float(re.search(r'_R([\d.]+)_',i)[1]) for i in byid if i.startswith('Hchain/chain_30_O')})
    print('R    e_inf      a        b     | blind: N predicted found(err) diff in 1e-5')
    for R in Rs:
        e={}
        for N in(10,30,50):
            r=rows(N,R,'sto6g','DMRG|FCI|LDMRG')
            if r: e[N]=r[0][0]
        if len(e)<3: print(R,'missing',e); continue
        A=np.array([[1,1/n,1/n**2] for n in e]); c=np.linalg.solve(A,np.array(list(e.values())))
        s=[]
        for N in(4,6,8,12,20,22,70,102):
            for q in rows(N,R,'sto6g','ph-AFQMC|DMRG|FCI|LDMRG')[:1]:
                p=c@[1,1/N,1/N**2]; s.append('%d %.6f %.6f(%.0e) %+.1f'%(N,p,q[0],q[1],(p-q[0])*1e5))
        print('%-4g %.6f %.5f %.4f |'%(R,*c),' ; '.join(s))
