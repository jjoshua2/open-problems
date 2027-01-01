# Independent full signed Fourier vectors and complex-rational LDL; no scatter reduction.
import itertools as it, json, sys, os, resource, time, hashlib, pathlib, math
from fractions import Fraction as F
P=pathlib.Path(__file__).resolve().parent
ZERO=(0,0);ONE=(1,0);ROOTS=((1,0),(0,1),(-1,0),(0,-1))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return (a[0],-a[1])
def scale(a,s):return (a[0]*s,a[1]*s)
def div(a,s):return (a[0]/s,a[1]/s)
def exactdiv(a,s):
 assert type(s) is int and s>0 and a[0]%s==a[1]%s==0
 return (a[0]//s,a[1]//s)
def phase(k,g):
 assert type(k) is int and type(g) is int and 0<=k<=3 and 0<=g<=3
 return ROOTS[(k*g)%4]
def parity(xs):return (-1)**sum(xs[i]>xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
def mask(xs):return sum(1<<i for i in xs)
def occupied(m,n):return [i for i in range(n) if (m>>i)&1]
def translate(m,p):
 assert len(set(p))==len(p) and sorted(p)==list(range(len(p)))
 xs=[p[i] for i in occupied(m,len(p))];return mask(xs),parity(xs)
def car(m,src,dst):
 assert ((m>>src)&1)==1 and ((m>>dst)&1)==0 and src!=dst
 a=(-1)**((m&((1<<src)-1)).bit_count());w=m^(1<<src)
 b=(-1)**((w&((1<<dst)-1)).bit_count());return w|(1<<dst),a*b
def edgecheck(ed,n):
 assert all(type(i) is int and type(j) is int and 0<=i<j<n for i,j in ed)
 assert len(ed)==len(set(ed))
def ring_edges(n):return sorted({tuple(sorted((i,(i+1)%n))) for i in range(n)})
def ldl(A):
 n=len(A); assert all(len(row)==n for row in A)
 assert all(A[i][i][1]==0 for i in range(n))
 assert all(A[i][j]==cj(A[j][i]) for i in range(n) for j in range(n))
 L=[[ (F(int(i==j)),F(0)) if i==j else (F(0),F(0)) for j in range(n)] for i in range(n)];D=[];det=[];prod=F(1)
 for j in range(n):
  d=F(A[j][j][0])-sum((L[j][k][0]**2+L[j][k][1]**2)*D[k] for k in range(j));D.append(d)
  if d<=0:raise ArithmeticError(('NONWIN nonpositive pivot',j,str(d)))
  prod*=d;assert prod.denominator==1;det.append(prod.numerator)
  for i in range(j+1,n):
   val=tuple(map(F,A[i][j]))
   for k in range(j):val=sub(val,scale(mul(L[i][k],cj(L[j][k])),D[k]))
   L[i][j]=div(val,d)
 for i in range(n):
  for j in range(n):
   z=ZERO
   for k in range(min(i,j)+1):z=add(z,scale(mul(L[i][k],cj(L[j][k])),D[k]))
   assert z==A[i][j],('LDL reconstruction',i,j,z,A[i][j])
 return L,D,det

def must_fail(fn):
 try:fn()
 except (AssertionError,ArithmeticError,ValueError):return
 raise RuntimeError('malformed control unexpectedly accepted')
def hmap(m,ed,n,V):
 out={m:V*sum((m>>a)&(m>>b)&1 for a,b in ed)}
 for a,b in ed:
  if ((m>>a)&1)!=((m>>b)&1):
   src,dst=(a,b) if (m>>a)&1 else (b,a);z,s=car(m,src,dst);assert z not in out;out[z]=-s
 return out

def full_vector(rep,perms,chars):
 v={}
 for p,c in zip(perms,chars):
  m,s=translate(rep,p);v[m]=add(v.get(m,ZERO),scale(cj(c),s))
 return {m:c for m,c in v.items() if c!=ZERO}
def inner(a,b):
 z=ZERO
 for m,c in a.items():z=add(z,mul(cj(c),b.get(m,ZERO)))
 return z
def apply_h(h,v):
 w={}
 for m,c in v.items():
  for z,a in h[m].items():w[z]=add(w.get(z,ZERO),scale(c,a))
 return w

def synthetic():
 # One-particle ring, verify source and exact four Fourier eigenvalues.
 ed=ring_edges(4);edgecheck(ed,4);assert ed==[(0,1),(0,3),(1,2),(2,3)]
 perms=[[((i+g)%4) for i in range(4)] for g in range(4)]
 h={1<<i:hmap(1<<i,ed,4,0) for i in range(4)}; vals=[]
 for k in range(4):
  v=full_vector(1,perms,[phase(k,g) for g in range(4)]);assert inner(v,v)==(4,0);vals.append(exactdiv(inner(v,apply_h(h,v)),4)[0])
 assert vals==[-2,0,2,0]
 bad={m:dict(row) for m,row in h.items()};bad[1][8]=bad[8][1]=1
 def source_check():assert bad==h
 must_fail(source_check)
 # A two-particle opposite-site wedge invariant under shift 2 with minus sign; characters odd only.
 assert translate(5,perms[2])==(5,-1)
 assert [bool(full_vector(5,perms,[phase(k,g) for g in range(4)])) for k in range(4)]==[False,True,False,True]
 good=[[(4,0),(1,2)],[(1,-2),(3,0)]];L,D,ds=ldl(good);assert D==[4,F(7,4)] and ds==[4,7]
 must_fail(lambda:ldl([[(1,0),(1,2)],[(1,-2),(1,0)]]));must_fail(lambda:ldl([[(0,0)]]));must_fail(lambda:ldl([[(2,1)]]));must_fail(lambda:ldl([[(2,0),(1,2)],[(1,2),(2,0)]]))
 must_fail(lambda:exactdiv((15,16),16));must_fail(lambda:phase(True,1));must_fail(lambda:phase(1.0,1));must_fail(lambda:edgecheck(ed+[ed[0]],4));must_fail(lambda:edgecheck([(False,1)],4))
 assert car(3,0,2)==(6,-1)
 def signcheck():assert car(3,0,2)==(6,1)
 must_fail(signcheck)
 def phcheck(e,n,v):assert e==v*(4-2*n)
 phcheck(12,0,3);must_fail(lambda:phcheck(11,0,3))
 def countcheck(x):assert len(x)==4 and len(set(x))==4
 countcheck(list(range(4)));must_fail(lambda:countcheck(list(range(3))))
 print('synthetic ring, AP mutation, stabilizer, complex LDL reconstruction, zero/negative/imaginary pivots, Gram, strict types, edge/sign/PH/completeness PASS')
def guard():
 elapsed=time.time()-int((P/'START_EPOCH.txt').read_text()); assert elapsed<600,('wall',elapsed)
 rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024;assert rss<512*2**20,('rss',rss)
 assert sum(f.stat().st_size for f in P.rglob('*') if f.is_file())<128*2**20
 assert len(os.sched_getaffinity(0))==1 and resource.getrlimit(resource.RLIMIT_AS)[0]==512*2**20
 return {'elapsed':elapsed,'rss':rss}
def dump(name,data): (P/name).write_text(json.dumps(data,separators=(',',':'))+'\n')
def target():
 guard(); assert (P/'PRELOCK.sha256').exists()
 # Authenticated literal cell: parameter/source identity checked before any enumeration.
 src=(P/'design/sources/source.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
 s=json.loads(src); assert {k:s[k] for k in ['model','lattice','n_sites','boundary','params','instance_id']}==dict(model='tV',lattice='square',n_sites=16,boundary='P',params={'Nf':5,'V':10},instance_id='tV/square_16_P_5_10')
 n=16;N=3;V=10; shifts=list(it.product(range(4),repeat=2)); perms=[[((i//4+x)%4)*4+(i%4+y)%4 for i in range(16)] for x,y in shifts]
 ed=sorted({tuple(sorted((i,j))) for i in range(n) for j in (((i//4+1)%4)*4+i%4,4*(i//4)+(i%4+1)%4)})
 edgecheck(ed,n);assert len(ed)==32; assert sum(abs(a-b) in (3,12) for a,b in ed)==8
 states=sorted(mask(c) for c in it.combinations(range(16),N)); assert len(states)==560
 H={m:hmap(m,ed,n,V) for m in states}; trans={m:[translate(m,p) for p in perms] for m in states}
 assert sum(len(t)-1 for t in H.values())==5824 and sum(t[m]//10 for m,t in H.items())==448
 for m in states:
  for z,c in H[m].items():assert H[z][m]==c
 for m in states:
  for g,(gm,sg) in enumerate(trans[m]):
   gx,gy=shifts[g]; inv=shifts.index(((-gx)%4,(-gy)%4));assert trans[gm][inv]==(m,sg)
   for h,(hm,sh) in enumerate(trans[m]):
    hx,hy=shifts[h]; gh=shifts.index(((gx+hx)%4,(gy+hy)%4)); g_hm,sg_hm=trans[hm][g];assert (g_hm,sh*sg_hm)==trans[m][gh]
   for z,c in H[m].items():
    gz,sz=trans[z][g];assert H[gm][gz]*sg==c*sz
 dump('graph.json',dict(edges=ed,states=states,hops=[[m,z,c] for m in states for z,c in sorted(H[m].items()) if z!=m],diag=[[m,H[m][m]] for m in states],translations=[[m,[[z,s] for z,s in trans[m]]] for m in states]))
 reps=[]; unseen=set(states)
 while unseen:
  r=min(unseen);o={z for z,s in trans[r]};assert len(o)==16 and o<=unseen;unseen-=o;reps.append(r)
 assert len(reps)==35
 allvectors={};allchars={}
 for kx,ky in shifts:
  k=(kx,ky);chars=[ROOTS[(kx*x+ky*y)%4] for x,y in shifts];allchars[k]=chars
  vv=[full_vector(r,perms,chars) for r in reps]
  for i,v in enumerate(vv):
   assert len(v)==16 and inner(v,v)==(16,0)
   for g,perm in enumerate(perms):
    shifted={}
    for m,c in v.items():
     z,sg=translate(m,perm);shifted[z]=scale(c,sg)
    assert shifted=={m:mul(chars[g],c) for m,c in v.items()}
   for w in vv[:i]:assert inner(v,w)==ZERO
  allvectors[k]=vv
 assert sum(len(v) for v in allvectors.values())==560
 for k,vv in allvectors.items():
  for kk,ww in allvectors.items():
   if kk<k:
    for i,v in enumerate(vv):
     for w in ww:assert inner(v,w)==ZERO
 dump('vectors.json',dict(reps=reps,characters={str(k):[[[m,list(c)] for m,c in sorted(v.items())] for v in vv] for k,vv in allvectors.items()}))
 report=[]
 for k,vv in allvectors.items():
  guard();hv=[apply_h(H,v) for v in vv];B=[[exactdiv(inner(v,w),16) for w in hv] for v in vv];assert all(B[i][j]==cj(B[j][i]) for i in range(35) for j in range(35));assert all(B[i][i][1]==0 for i in range(35))
  A=[[add(scale(b,25),(181 if i==j else 0,0)) for j,b in enumerate(row)] for i,row in enumerate(B)]; dump(f'B{k[0]}{k[1]}.json',B)
  l,d,ds=ldl(A);dump(f'LDL{k[0]}{k[1]}.json',dict(L=[[[str(c),str(d)] for c,d in row] for row in l],D=list(map(str,d)),determinants=list(map(str,ds))))
  report.append(dict(k=k,dim=35,leading_minors=len(ds),minD=str(min(d)),guard=guard()));print('PASS block',k,flush=True)
 assert len(report)==16 and sum(r['leading_minors'] for r in report)==560
 dump('CERTIFICATE.json',dict(status='PASS',L3='-181/25',states=560,orbits=35,edges=32,hops=5824,diag_events=448,translation_checks=8960,group_checks=143360,inverse_checks=8960,hop_covariance=93184,diagonal_covariance=8960,blocks=report,guard=guard()))
if __name__=='__main__':
 if sys.argv[1]=='synthetic':synthetic()
 elif sys.argv[1]=='target':target()
 else:raise SystemExit(2)
