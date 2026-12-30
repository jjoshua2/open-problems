from common import *
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
states,ix,edges=basis(M);n=len(states);assert states[0]==(0,0,0,0,0) and n==33649
diags=[diag(s,1) for s in states];W=[metric(s,M) for s in states];assert all(W[i]*C==W[j]*B*v for i,j,k,v in edges)
tsv('M18-basis.tsv',[(i,*s,diags[i],W[i]) for i,s in enumerate(states)]);tsv('M18-edges.tsv',edges)
a=math.sqrt(float(c))
rows=np.empty(n+2*len(edges),np.int32);cols=rows.copy();vals=np.empty(len(rows),np.float64)
rows[:n]=cols[:n]=np.arange(n);vals[:n]=[float(F(x,B)) for x in diags]
for e,(i,j,k,v) in enumerate(edges):
 p=n+2*e;rows[p]=i;cols[p]=j;rows[p+1]=j;cols[p+1]=i;vals[p]=vals[p+1]=-a*math.sqrt(v)
H=coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsr();assert H.nnz==len(rows) and (H-H.T).nnz==0
v0=np.zeros(n);v0[0]=1
ev,cv=eigsh(H,k=1,which='SA',ncv=48,maxiter=500,tol=1e-13,v0=v0)
assert len(ev)==1 and np.isfinite(ev[0]);vec=cv[:,0];assert np.all(np.isfinite(vec)) and abs(np.linalg.norm(vec)-1)<1e-12
if vec[np.flatnonzero(vec)[0]]<0:vec=-vec
bare=vec*np.array([math.sqrt(math.prod(FACT[x] for x in s))/(a**sum(s)) for s in states],np.float64);bare/=np.max(np.abs(bare))
native=[float(x) for x in bare];tsv('native.tsv',[(i,format(x,'.17g')) for i,x in enumerate(native)])
q=[]
for i,x in enumerate(native):
 y=F(x)*10**12;sg=-1 if y<0 else 1;y=abs(y);z=sg*((2*y.numerator+y.denominator)//(2*y.denominator));q.append((i,*states[i],z))
assert max(abs(r[-1]) for r in q)==10**12
tsv('q.tsv',q);Path('CANDIDATE.sha256').write_text(f"{sha('q.tsv')}  q.tsv\n")
dump('proposal-census.json',dict(rank=M,n=n,creation=len(edges),seed=0,mode=1,q_sha=sha('q.tsv'),G=G,D=D,C=C,B=B))
print('SOLE q frozen',sha('q.tsv'),flush=True)
