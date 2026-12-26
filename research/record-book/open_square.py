"""Square Heisenberg antiferromagnet with open edges: the total energy is e L^2 + s L + k + d/L + ... .
Fit Sandvik's exact simulation energies, test by leaving each size out, then read off the seven sizes that are still open problems."""
import sys
from groups import *
import csv, numpy as np
P={r['instance_id']:r for r in csv.DictReader(open('data/progress.csv'))}
X=[]
for i in byid:
    if i.startswith('Heisenberg/square_') and i.endswith('_O'):
        rr=[r for r in byid[i] if r['bt']=='exact' and 'High-precision' in str(r['ref'])]
        if rr: r=rr[0]; N=r['N']; X.append((round(N**.5),r['E']/N/4,r['s']/N/4))
X.sort(); L=np.array([x[0] for x in X],float); e=np.array([x[1] for x in X]); s=np.array([x[2] for x in X])
def fit(L,e,s,p):
    A=np.array([L**-k for k in range(p+1)]).T/s[:,None]; C=np.linalg.inv(A.T@A); c=C@A.T@(e/s); return c,C,((A@c-e/s)**2).sum()
def pred(c,C,l): a=np.array([l**-k for k in range(len(c))]); return a@c,np.sqrt(a@C@a)
if __name__=='__main__':
    print('sizes',L.astype(int))
    for Lmin in(8,10,12,14):
        for p in(3,4,5):
            m=L>=Lmin; c,C,x=fit(L[m],e[m],s[m],p); loo=[]
            for j in np.flatnonzero(m):
                k=m.copy(); k[j]=False
                if 0<sum(k)-p-1 and L[j] not in(L[m].min(),L[m].max()): c1,C1,_=fit(L[k],e[k],s[k],p); q,sq=pred(c1,C1,L[j]); loo.append((q-e[j])/np.hypot(sq,s[j]))
            print('L>=%d order %d: chi2 %.1f for %d dof, bulk %.7f, edge %.5f; left-out misses rms %.2f sigma'%(Lmin,p,x,m.sum()-p-1,c[0],c[1],np.sqrt(np.mean(np.square(loo)))))
    m=L>=10; c,C,x=fit(L[m],e[m],s[m],4)
    c5,C5,_=fit(L[L>=8],e[L>=8],s[L>=8],5)
    print('open sizes')
    for i in P:
        if i.startswith('Heisenberg/square_') and i.endswith('_O'):
            N=byid[i][0]['N']; l=N**.5; q,sq=pred(c,C,l); q5,s5=pred(c5,C5,l); b=float(P[i]['listed_energy']); print('  %-28s exact %.7f(%.0e) [other fit %.7f]  best listed %.7f  room %.6f = %.4f%%'%(i,q,sq,q5,b,b-q,100*(b-q)/-b))
