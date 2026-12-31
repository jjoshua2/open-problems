import itertools as it,hashlib,json,time,resource
from fractions import Fraction as F
from pathlib import Path
t=time.monotonic()
D=Path('../p36_u4_doublon_event_star_design')
src=(D/'source.json').read_bytes()
assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='302888552fcf444889479aa0fd84575a694c00e4'
j=json.loads(src);assert j['instance_id']=='Hubbard/square_36_P_18_4' and j['n_sites']==36 and j['boundary']=='P' and j['params']=={'Nf':18,'U':4}
for p,h in [('prior-peer.sha256','fe729cf86787907e6b198da4f5791d56d661634a07b489608713290de9bf9227'),('prior-author.sha256','ac1e95887328891b734bfe5a74d478a4792ab812ae6668d81396ea24591a4c14')]:
 assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
r=json.load(open('prior-result.json'));U=F(r['outward_total']);assert F(r['raw_total'])<=U==F('-30.0625093822')
# Literal 6x6 periodic x+y*6 torus.
bonds=set()
for x,y in it.product(range(6),repeat=2):
 u=x+6*y
 for v in ((x+1)%6+6*y,x+6*((y+1)%6)):bonds.add(tuple(sorted((u,v))))
assert len(bonds)==72
adj={i:sorted(j if i==k else k for j,k in bonds if i in (j,k)) for i in range(36)}
assert all(len(a)==len(set(a))==4 for a in adj.values())
assert sum(len(a) for a in adj.values())==144
# site-major local order (i↑,i↓,j↑,j↓). Explicit CAR annihilation then creation.
def hop(m,a,b):
 if not (m>>b&1) or (m>>a&1):return None
 s=(-1)**((m&((1<<b)-1)).bit_count());n=m^(1<<b)
 s*=(-1)**((n&((1<<a)-1)).bit_count())
 return n^(1<<a),-s
def T(m,i,j,orb):
 out={}
 for s in (0,1):
  for a,b in ((orb(i,s),orb(j,s)),(orb(j,s),orb(i,s))):
   v=hop(m,a,b)
   if v:
    n,c=v;out[n]=out.get(n,0)+c
 return out
P=[5,9,6,10];maps=[T(m,0,1,lambda i,s:2*i+s) for m in P]
assert maps[0]==maps[3]=={} and set(maps[1])==set(maps[2])=={3,12}
G=[[sum(a.get(k,0)*b.get(k,0) for k in set(a)|set(b)) for b in maps] for a in maps]
assert G==[[0,0,0,0],[0,2,-2,0],[0,-2,2,0],[0,0,0,0]]
# Site-major and spin-major, compare full CAR after exact occupied wedge permutation.
# Spectators filled one/site; six configurations per bond exercise varied parity.
def sign(order):return (-1)**sum(x>y for i,x in enumerate(order) for y in order[i+1:])
def perm(m,order):
 a=[order[i] for i in range(len(order)) if m>>i&1]
 return sum(1<<i for i in a),sign(a)
gchecks=0
for i,j in sorted(bonds):
 local=[2*i,2*i+1,2*j,2*j+1]; others=[k for k in range(72) if k not in local]
 order=local+others
 assert len(set(order))==72
 for pat in range(6):
  # local-first ordering with arbitrary representative single-electron spectators
  spect=sum(1<<order.index(2*k+((k*pat+k//(pat+1)+pat)%2)) for k in range(36) if k not in (i,j))
  for m,a in zip(P,maps):
   l=spect|m; w,sg=perm(l,order)
   for orb in (lambda i,s:2*i+s,lambda i,s:i+36*s):
    conversion=[orb(k//2,k%2) for k in range(72)]
    native,ph=perm(w,conversion)
    expected={}
    for v,c in a.items():
     w2,sg2=perm(spect|v,order);n2,ph2=perm(w2,conversion)
     expected[n2]=c*sg*sg2*ph*ph2
     defects=tuple(k for k in range(36) if ((n2>>orb(k,0))&1)+((n2>>orb(k,1))&1)!=1)
     assert defects==(i,j)
    assert T(native,i,j,orb)==expected
    gchecks+=1
# Exact 32 x32 star: 5I-2 sum singlet projectors, opposite spins contribute diag1, offdiag -1.
B=[[0]*32 for _ in range(32)]
for m in range(32):
 B[m][m]=5
 for i in range(1,5):
  if (m&1)!=((m>>i)&1):
   B[m][m]-=1;B[m][m^1^(1<<i)]+=1
assert all(B[i][j]==B[j][i] for i in range(32) for j in range(32))
# Exact PSD LDL with zero pivots requiring residual row=0.
A=[list(map(F,row)) for row in B];piv=[]
for k in range(32):
 p=A[k][k];assert p>=0;piv.append(p)
 if p==0:assert all(A[i][k]==0 for i in range(k+1,32))
 else:
  for i in range(k+1,32):
   for j in range(i,32):A[j][i]-=A[j][k]*A[i][k]/p;A[i][j]=A[j][i]
assert len(piv)==32
C=4*F(36,2)*F(5,2);coarse=4*len(bonds);assert C==180 and coarse==288
p0=C/(U*U+C);pc=coarse/(U*U+coarse)
assert p0<=F(1,6) and pc-p0>=F(1,20)
result={'U':str(U),'bonds':list(sorted(bonds)),'neighbors':adj,'local_gram':G,'local_maps':maps,'embedding_checks':gchecks,'star_matrix':B,'star_pivots':[str(x) for x in piv],'C':str(C),'coarse_C':coarse,'p0_upper':str(p0),'at_least_one_lower':str(1-p0),'coarse_p0_upper':str(pc),'tightening':str(pc-p0),'primary':True,'secondary':True}
Path('independent.json').write_text(json.dumps(result,indent=2))
print('C',C,'p0',p0,float(p0),'p>=1',1-p0,float(1-p0),'coarse',pc,float(pc),'gain',pc-p0,float(pc-p0),'checks',gchecks,'zero pivots',piv.count(0))
print('elapsed',time.monotonic()-t,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
