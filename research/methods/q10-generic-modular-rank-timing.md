# OAI-Q10 unrelated modular rank feasibility
One CPU8, Python3.12.16, timeout30s, native exit0, peak RSS15872KiB. No actual QMBL matrix, source or target. B strictly diagonally dominant integer matrix, A=[B,BC] with sparse integer C and redundant row combinations, permuted rows. Fraction RREF and modular RREF centered lift agreed exactly. To certify rank over Q: independent pivot-column elimination mod prime p gives lower rank; integer AK=0 and exact identity in free rows prove nullity n-r, hence upper rank. No assumption that finite-field rank alone gives exact rank. General production kernels may require rational reconstruction or CRT; reject if exact AK fails. Fraction RREF may be slower than optimized fraction-free Bareiss, so these timings are toy comparison only.

Exact observed stdout:
```json
{
  "cpu": [
    8
  ],
  "python": "3.12.16",
  "rows": [
    {
      "shape": [
        60,
        60
      ],
      "rank": 48,
      "nnz": 762,
      "matrix_sha": "51592630c7e5e666d2c2d08e120de5b338166c6a9366101ca895a9431f00aaf8",
      "fraction_rref_s": 0.157312969,
      "mod_proposal_s": 0.015132421,
      "independent_cert_s": 0.017404304,
      "speed_ratio": 4.83493556896092
    },
    {
      "shape": [
        120,
        120
      ],
      "rank": 96,
      "nnz": 1633,
      "matrix_sha": "8ecc3689a2c35a28da90dd75c730260eb4289f6613a3d4116cf62fdb5931b4e2",
      "fraction_rref_s": 2.032960393,
      "mod_proposal_s": 0.090778528,
      "independent_cert_s": 0.04443575,
      "speed_ratio": 15.035101492758038
    },
    {
      "shape": [
        180,
        180
      ],
      "rank": 144,
      "nnz": 2509,
      "matrix_sha": "27cd439b4ee73979fffbb6cb295aa011264a4857089b48dcd5faa79ae8443814",
      "fraction_rref_s": 6.115352539,
      "mod_proposal_s": 0.501891387,
      "independent_cert_s": 0.208735362,
      "speed_ratio": 8.605576060295473
    }
  ],
  "controls": [
    "baseline",
    "kernel altered",
    "free-coordinate altered",
    "rank low",
    "rank high",
    "bad prime",
    "rational lift refused"
  ],
  "peak_rss_KiB": 15872
}
```
Exact source (stdin, no file writes):
```python
import os,time,json,random,resource,hashlib
from fractions import Fraction as F
P=2147483647
def make(r,n,seed):
    rng=random.Random(seed); k=n-r
    B=[[0]*r for _ in range(r)]
    for i in range(r):
        for j in rng.sample([z for z in range(r) if z!=i],5): B[i][j]=rng.choice([-2,-1,1,2])
        B[i][i]=1+sum(map(abs,B[i]))
    C=[[0]*k for _ in range(r)]
    for j in range(k):
        for i in rng.sample(range(r),4): C[i][j]=rng.choice([-3,-2,-1,1,2,3])
    a=[row+[sum(row[i]*C[i][j] for i in range(r) if row[i]) for j in range(k)] for row in B]
    for j in range(r//4):
        i,l=rng.sample(range(r),2);a.append([x-2*y for x,y in zip(a[i],a[l])])
    order=list(range(len(a)));rng.shuffle(order)
    return [a[i] for i in order]
def rr(A,p=None):
    B=[[v%p for v in row] if p else list(map(F,row)) for row in A];m=len(B);n=len(B[0]); piv=[];r=0
    for j in range(n):
        i=next((i for i in range(r,m) if B[i][j]),None)
        if i is None:continue
        B[r],B[i]=B[i],B[r];u=B[r]
        z=pow(u[j],-1,p) if p else 1/u[j]
        if p:u[j:]=[(v*z)%p for v in u[j:]]
        else:u[j:]=[v*z for v in u[j:]]
        for i,v in enumerate(B):
            if i==r or not v[j]:continue
            z=v[j]
            if p:v[j:]=[(a-z*b)%p for a,b in zip(v[j:],u[j:])]
            else:v[j:]=[a-z*b for a,b in zip(v[j:],u[j:])]
        piv.append(j);r+=1
        if r==m:break
    free=[i for i in range(n) if i not in piv]
    K=[[int(i==j) if i in free else -B[piv.index(i)][j] for j in free] for i in range(n)]
    if p:K=[[int(v%p-p if v%p>p//2 else v%p) for v in row]for row in K]
    return piv,free,K
def cert(A,piv,free,K,claimed,p=P):
    n=len(A[0])
    if claimed!=len(piv) or len(free)!=n-claimed or sorted(piv+free)!=list(range(n)) or len(K)!=n or any(len(row)!=len(free) or any(type(x)!=int for x in row) for row in K): return False
    if any(K[i][j]!=int(t==j) for t,i in enumerate(free) for j in range(len(free))): return False
    if any(sum(v*K[i][j] for i,v in enumerate(row) if v)!=0 for row in A for j in range(len(free))): return False
    # modular pivot evidence independently replay rank of pivot submatrix only, row echelon
    M=[[row[i]%p for i in piv] for row in A]; r=0
    for j in range(claimed):
        k=next((k for k in range(r,len(M)) if M[k][j]),None)
        if k is None:return False
        M[r],M[k]=M[k],M[r];a=M[r];z=pow(a[j],-1,p)
        for k in range(r+1,len(M)):
            v=M[k];x=v[j]*z%p
            if x:v[j:]=[(y-x*w)%p for y,w in zip(v[j:],a[j:])]
        r+=1
    return True
def timed(fn):
    t=time.perf_counter_ns();v=fn();return v,(time.perf_counter_ns()-t)/1e9
out=[]
for r,n in [(48,60),(96,120),(144,180)]:
    A=make(r,n,29001+r)
    (a,b,c),tf=timed(lambda:rr(A))
    (i,j,K),tm=timed(lambda:rr(A,P))
    ok,tc=timed(lambda:cert(A,i,j,K,r))
    assert ok and (a,b,c)==(i,j,K)
    out.append(dict(shape=[len(A),n],rank=r,nnz=sum(v!=0 for row in A for v in row),matrix_sha=hashlib.sha256(json.dumps(A,separators=(',',':')).encode()).hexdigest(),fraction_rref_s=tf,mod_proposal_s=tm,independent_cert_s=tc,speed_ratio=tf/(tm+tc)))
# independent small fixture and real negative checks
A=make(12,16,987);i,j,K=rr(A,P);assert cert(A,i,j,K,12)
bad=[v[:] for v in K];bad[i[0]][0]+=1;assert not cert(A,i,j,bad,12)
bad=[v[:] for v in K];bad[j[0]][0]=0;assert not cert(A,i,j,bad,12)
assert not cert(A,i,j,K,11) and not cert(A,i,j,K,13)
# even if exact nullspace correct, p annihilates pivot and cannot prove rank
assert not cert([[P,0]],[0],[1],[[0],[1]],1)
# centered lift fails exact kernel for rational coefficient requiring denominator
A=[[2,1]];i,j,K=rr(A,P);assert not cert(A,i,j,K,1)
print(json.dumps(dict(cpu=list(os.sched_getaffinity(0)),python=__import__('sys').version.split()[0],rows=out,controls=['baseline','kernel altered','free-coordinate altered','rank low','rank high','bad prime','rational lift refused'],peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2))
```
