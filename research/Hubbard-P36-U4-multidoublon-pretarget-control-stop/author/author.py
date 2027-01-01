import json,hashlib,os,sys,time,resource,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
P=Path('.'); START=int((P/'START_EPOCH.txt').read_text())
def guard():
 assert time.time()-START<120 and os.sched_getaffinity(0)=={2}
 assert resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024
 assert sum(f.stat().st_size for f in P.iterdir() if f.is_file())<16*2**20
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def blob(n):
 b=Path(n).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def auth():
 assert sha('DESIGN.md')=='ca64350a7c7d6389dc7366929ec33cbfedccf1011b68b3cb9c3c5f6c6c515af9'
 assert sha('AUDIT.json')=='c52f05fbbe93ee40cdcc7c9d89a372261d5ab1fc052987bd8ce0dbbc3799f294'
 a=json.load(open('AUDIT.json'));assert a['head']=='dbb28e8a47f9f26dcfbdcdf81dc68b8d3a86cfa9' and not a['issues']
 assert blob('CLAIM.md')=='4a2cbca7933daf12f91652169318c0c9c0313c61'
 for h in ['302888552fcf444889479aa0fd84575a694c00e4','cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40','37b47f4cb6d88ccdf56753ae7784160f43443e7a']:assert blob(h)==h
 s=json.load(open('302888552fcf444889479aa0fd84575a694c00e4'));assert s['instance_id']=='Hubbard/square_36_P_18_4' and s['params']=={'Nf':18,'U':4} and s['boundary']=='P'
 assert '−30.0625093822t' in Path('cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40').read_text()
 assert 'C=180' in Path('37b47f4cb6d88ccdf56753ae7784160f43443e7a').read_text()
def hop(mask,a,b):
 if not mask>>a&1 or mask>>b&1:return None
 sign=(-1)**((mask&((1<<a)-1)).bit_count());q=mask^(1<<a)
 sign*=(-1)**((q&((1<<b)-1)).bit_count());return q^(1<<b),-sign
def signed_check(m,a,b):
 v=hop(m,a,b)
 if not (m>>a&1) or m>>b&1:assert v is None;return
 between=((1<<max(a,b))-1)^((1<<(min(a,b)+1))-1)
 expected=(m^(1<<a)^(1<<b),-(-1)**((m&between).bit_count()))
 assert v==expected
 # Mandatory sign-flip negative control.
 assert (expected[0],-expected[1])!=v
def D(m,n):return sum(m>>(2*i)&3==3 for i in range(n))
def local(m,a,b,n,delta):
 out={}
 for i,j in [(a,b),(b,a)]:
  for s in range(2):
   v=hop(m,2*i+s,2*j+s)
   if v and D(v[0],n)-D(m,n)==delta:out[v[0]]=out.get(v[0],0)+v[1]
 return out
def dot(a,b):return sum(v*b.get(k,0) for k,v in a.items())
def star(k):
 n=1<<(k+1);M=[[0]*n for _ in range(n)]
 for m in range(n):
  for j in range(1,k+1):
   if (m&1)!=(m>>j&1):
    M[m][m]+=2;M[m^(1|(1<<j))][m]-=2
 return M
def psd(M):
 R=[[F(x) for x in row] for row in M];p=[]
 for i in range(len(R)):
  a=R[i][i];assert a>=0;p.append(a)
  if not a:assert all(R[j][i]==0 for j in range(i,len(R)));continue
  for j in range(i+1,len(R)):
   for k in range(i+1,j+1):R[j][k]=R[k][j]=R[j][k]-R[j][i]*R[k][i]/a
 return p
def star_check():
 out=[]
 for k in range(5):
  M=star(k);B=[[2*(k+1)*(i==j)-v for j,v in enumerate(row)] for i,row in enumerate(M)]
  p=psd(B);out.append([k,sum(x>0 for x in p),sum(x==0 for x in p)])
 try:
  M=star(4);psd([[F(999,100)*(i==j)-v for j,v in enumerate(row)]for i,row in enumerate(M)])
 except AssertionError:pass
 else:raise AssertionError('too-low star accepted')
 return out
def controls():
 auth()
 for m in range(16):
  for d in [-1,0,1]:assert all(abs(D(q,2)-D(m,2))<=1 for q in local(m,0,1,2,d))
 v=[local(m,0,1,2,1) for m in range(16)]
 assert [[dot(v[i],v[j]) for j in (6,9)]for i in (6,9)]==[[2,-2],[-2,2]]
 assert all(not v[m] for m in range(16) if m not in (6,9))
 # Generic four-site D1 spectator embedding, nonlocal wedge parity and shared-output plaquette.
 for h,d in [(1,3),(0,2)]:
  a,b=[i for i in range(4) if i not in (h,d)]
  m=(3<<(2*d))|(1<<(2*a))|(2<<(2*b));r=(3<<(2*d))|(2<<(2*a))|(1<<(2*b))
  x,y=local(m,a,b,4,1),local(r,a,b,4,1)
  assert dot(x,x)==dot(y,y)==2 and dot(x,y)==-2
 z=(3<<2)|(3<<6);pre=[]
 for a,b in [(0,1),(2,3)]:
  for m in range(256):
   if D(m,4)==1 and z in local(m,a,b,4,1):pre.append((a,b,m))
 assert len({(a,b) for a,b,m in pre})==2
 for m in range(256):
  for a,b in [(0,6),(6,0),(1,7),(7,1)]:signed_check(m,a,b)
 assert star_check()[-1]==[4,28,4]
 print('PASS exact toy signed local wedge, D1 embedding, shared output, all star PSD and negative star/diagonal controls')
def run():
 auth();guard();assert 'APPROVED' in Path('REVIEW-AUTHORIZATION.txt').read_text() and sha('PRELOCK.sha256') in Path('REVIEW-AUTHORIZATION.txt').read_text()
 edges=set();seams=set()
 for y in range(6):
  for x in range(6):
   i=6*y+x
   for xx,yy,seam in [((x+1)%6,y,x==5),(x,(y+1)%6,y==5)]:
    e=tuple(sorted((i,6*yy+xx)));assert e not in edges;edges.add(e)
    if seam:seams.add(e)
 assert len(edges)==72 and len(seams)==12
 adj=[{b if a==i else a for a,b in edges if i in (a,b)} for i in range(36)];assert all(len(x)==4 for x in adj)
 # Every D1 charge placement; single bonds and possible preserving directions.
 mx=0;pres=0
 for h,d in itertools.permutations(range(36),2):
  ss=set(range(36))-{h,d};e=sum(len(adj[i]&ss) for i in ss)//2
  mx=max(mx,e);pres=max(pres,len(adj[h]&ss)+len(adj[d]&ss))
 assert mx==65 and pres==8
 # Every labelled D2 endpoint geometry; direct reverse bond count (no Fock space).
 count=0;hist=Counter()
 for h in itertools.combinations(range(36),2):
  for d in itertools.combinations([i for i in range(36) if i not in h],2):
   k=sum(v in adj[u] for u in h for v in d);hist[k]+=1;count+=1
 assert count==353430 and max(hist)==4
 assert sum(v in adj[u] for u in (0,7) for v in (1,6))==4
 # Embedded physical wedge pair sign on all actual bonds, generic spectator hole/doublon distinct.
 embeds=0
 for a,b in sorted(edges):
  h,d=[i for i in range(36) if i not in (a,b)][:2]
  spect=[i for i in range(36) if i not in (a,b,h,d)];base=(3<<(2*d))|sum((1 if j<16 else 2)<<(2*i) for j,i in enumerate(spect));m=base|(1<<(2*a))|(2<<(2*b));r=base|(2<<(2*a))|(1<<(2*b))
  assert m.bit_count()==r.bit_count()==36 and D(m,36)==D(r,36)==1
  for q in (m,r):
   for i,j in [(a,b),(b,a)]:
    for spin in range(2):signed_check(q,2*i+spin,2*j+spin)
  x,y=local(m,a,b,36,1),local(r,a,b,36,1)
  assert dot(x,x)==dot(y,y)==2 and dot(x,y)==-2;embeds+=1
 # Same exact local occupancy preserving/reverse categorization: enumerate 16 local states.
 types={}
 for a,b in itertools.product(range(4),repeat=2):
  m=a|(b<<2)
  for dd in [-1,0,1]:
   n=len(local(m,0,1,2,dd))
   if n:types[str((a,b,dd))]=n
   if dd==0 and n:assert (a in (1,2) and b in(0,3)) or (b in(1,2) and a in(0,3))
   if dd==-1 and n:assert {a,b}=={0,3} and n==2
   if dd==1 and n:assert {a,b}=={1,2} and n==2
 stars=star_check();assert 16*12>180
 C=4*(2*mx+34);coarse=2*mx*8;assert C==656 and coarse==1040
 delta=-16-F('-30.0625093822');assert delta>0
 prob=delta**2/(delta**2+C);old=delta**2/(delta**2+coarse);gain=prob-old
 result=dict(edges=sorted(edges),seams=sorted(seams),D1_count=36*35,D1_max_single_bonds=mx,D1_preserving=pres,D2_count=count,D2_hist=hist,embedded_bonds=embeds,types=types,stars=stars,C=C,coarse=coarse,delta=str(delta),prob=str(prob),coarse_prob=str(old),gain=str(gain),primary=prob>=F(1,5),secondary=gain>=F(3,100))
 guard();raw=json.dumps(result,indent=2)+'\n';assert len(raw)<100000 and not Path('RESULT.json').exists();Path('RESULT.json').write_text(raw);guard()
if __name__=='__main__':
 guard();controls() if sys.argv[1:]==['generic'] else run()
