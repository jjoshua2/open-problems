"""Which momentum transfers the correlation energy of a cell comes from, and where each ingredient fails."""
from ring import *
import ring
def cellprof(N,rs,dim,zeta=0,qmax=7):
    gs=2 if zeta==0 else 1; n1=N//gs
    r=range(-6,7); ks=sorted(itertools.product(r,repeat=dim),key=lambda k:sum(a*a for a in k))[:n1]
    occ=set(ks); L=(4*np.pi/3*N)**(1/3)*rs if dim==3 else np.sqrt(np.pi*N)*rs; b=2*np.pi/L; Om=L**dim
    kk=np.array(ks); ch=[];lab=[]
    for q in itertools.product(range(0,qmax+1),repeat=dim):
        q2=sum(a*a for a in q)
        if not(0<q2<=qmax*qmax and list(q)==sorted(q)): continue
        m=len(set(itertools.permutations(q)))*2**sum(a>0 for a in q)
        al=np.array([tuple(a) not in occ for a in kk+np.array(q)])
        if not al.any(): continue
        d=b*b*(q2/2+kk[al]@np.array(q)); u,c=np.unique(np.round(d/b/b,6),return_counts=True)
        ch.append((u*b*b,gs*c.astype(float),(4*np.pi/(b*b*q2) if dim==3 else 2*np.pi/(b*np.sqrt(q2)))/Om,m/2/N)); lab.append((q2,q,m,len(u)))
    o,p=solve(ch); return o,p,lab
for N,rs in ((14,1),(38,1)):
    o,p,lab=cellprof(N,rs,3)
    print('N',N,'rs',rs,'RPA %.6f'%o['RPA'],shares(o))
    idx=np.argsort([l[0] for l in lab],kind='stable')
    print('  q2 q mult distinct_d | share of E_c % | left by J, JB, JBT, JBTS (% of total E_c)')
    for i in idx[:16]:
        print('  ',lab[i][0],lab[i][1],lab[i][2],lab[i][3],'| %.2f |'%(100*p['RPA'][i]/o['RPA']),' '.join('%.3f'%(100*(p['RPA'][i]-p[k][i])/o['RPA']*1) for k in ('J','JB','JBT','JBTS')))
