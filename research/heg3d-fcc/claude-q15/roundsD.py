# D (opposite minus same spin pairs within 2 rs) of the first and last positions of the rounds runs of Dec 25, and the energy by quarter. No new sampling.
import numpy as np,glob,re,json
from multiprocessing import Pool
import heg
U={'130':(65,65),'140':(105,35),'152':(133,19),'178':(89,89),'184a':(115,69),'188':(141,47),'226':(113,113),'232':(145,87),'244':(183,61),'274':(137,137),'184b':(161,23),'216':(189,27)}
def one(f):
    m=re.search(r'/o(\w+?)_(\d+)\.json',f); c,rs=m[1],int(m[2])
    if c not in U or c in('184',): return None
    u=U[c]; n=sum(u); A,_,_=heg.cell('fcc',n,rs); Ai=np.linalg.inv(A); S=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@A; iu=np.triu_indices(n,1); sp=np.arange(n)<u[0]; same=(sp[:,None]==sp[None])[iu]
    def D(x):
        o=[]
        for r in x.reshape(-1,n,3):
            d=(r[:,None]-r[None])[iu]; d=d-np.round(d@Ai)@A; q=np.linalg.norm(d,axis=1); k=np.where(q<4*rs)[0]; w=np.min([np.linalg.norm(d[k]+v,axis=1) for v in S],0)<2*rs; o.append(float((w&~same[k]).sum())-(w&same[k]).sum())
        o=np.array(o); return o.mean(),o.std(ddof=1)/len(o)**.5
    z=np.load(f); s=np.load(f'f{c}_{rs}.npz',allow_pickle=True)['x']; e=z['e']
    if e.ndim<2 or len(e)<16: return None
    W=96; q=[e[i:i+4].mean() for i in range(0,16,4)]; se=e.mean(0).std(ddof=1)/e.shape[1]**.5
    return c,rs,len(s),D(np.resize(s,(512,s.shape[1]))[:W]),D(z['x'][:W]),q,se
if __name__=='__main__':
    import os; os.chdir('/home/claude/rounds/w')
    with Pool(2) as p:
        for r in p.imap(one,sorted(glob.glob('/home/claude/rounds/w/o*.json.ck.npz'))):
            if r: c,rs,l,a,b,q,se=r; print(f'| {c} | {rs} | {l} | {a[0]:.0f} ± {a[1]:.0f} | {b[0]:.0f} ± {b[1]:.0f} | {(b[0]-a[0])/np.hypot(a[1],b[1]):+.1f} | {" ".join(f"{v-q[0]:+.1f}" for v in q[1:])} | {se:.2f} |',flush=True)
