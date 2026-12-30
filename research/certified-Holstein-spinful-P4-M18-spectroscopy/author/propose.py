from common import *
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
receipt=[]
for name,nu,nd,K,seed,pole in sectors:
 states,index,diags,edges,W,rec=basis(M,nu,nd,K);n=len(states)
 assert (seed,0,0,0) in index;rec['seed']=index[(seed,0,0,0)];rec['seed_em']=seed
 tsv(name+'-M18-basis.tsv',[(i,*s,diags[i],W[i]) for i,s in enumerate(states)])
 tsv(name+'-M18-edges.tsv',edges)
 rows=np.empty(n+2*len(edges),np.int32);cols=rows.copy();vals=np.empty(len(rows),np.float64)
 rows[:n]=cols[:n]=np.arange(n);vals[:n]=diags
 for e,(i,j,sg,m,*_) in enumerate(edges):
  a=n+2*e;rows[a]=i;cols[a]=j;rows[a+1]=j;cols[a+1]=i;vals[a]=vals[a+1]=sg*math.sqrt(m)
 H=coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsr()
 assert H.nnz==len(rows) and (H-H.T).nnz==0
 v0=np.zeros(n);v0[rec['seed']]=1
 ev,cv=eigsh(H,k=1,which='SA',ncv=48,maxiter=500,tol=1e-13,v0=v0)
 c=cv[:,0];assert len(ev)==1 and np.isfinite(ev[0]) and np.all(np.isfinite(c)) and abs(np.linalg.norm(c)-1)<1e-12
 if c[np.flatnonzero(c)[0]]<0:c=-c
 bare=c*np.sqrt(np.array([FACT[x]*FACT[y]*FACT[z] for em,x,y,z in states],dtype=np.float64));bare/=np.max(np.abs(bare))
 out=[]
 for i,v in enumerate(bare):
  x=F(float(v))*10**12;sg=-1 if x<0 else 1;x=abs(x);q=sg*((2*x.numerator+x.denominator)//(2*x.denominator));out.append((i,*states[i],q))
 assert max(abs(r[-1]) for r in out)==10**12
 tsv(name+'-native.tsv',[(i,format(float(v),'.17g')) for i,v in enumerate(bare)])
 tsv(name+'-q.tsv',out);rec['q_sha']=sha(name+'-q.tsv');receipt.append(rec)
 print(name,'sole candidate frozen',rec['q_sha'],flush=True)
 del rows,cols,vals,H,v0,c,cv,bare
dump('proposal-census.json',receipt)
Path('CANDIDATE.sha256').write_text(''.join(f'{sha(name+"-q.tsv")}  {name}-q.tsv\n' for name,*_ in sectors))
