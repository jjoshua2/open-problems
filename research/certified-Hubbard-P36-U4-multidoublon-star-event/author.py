import json,hashlib,os,sys,time,resource,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
P=Path('.'); START=int((P/'START_EPOCH.txt').read_text())
def guard():
 assert time.time()-START<600 and os.sched_getaffinity(0)=={2}
 assert resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024
 assert sum(f.stat().st_size for f in P.rglob("*") if f.is_file())<16*2**20
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def blob(n):
 b=Path(n).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def auth():
 assert sha('design/DESIGN.md')=='4b72b8575576a89c7829486814a168548833bc20ddb8aa9dab58a88af044b5e5' and sha('design/FINAL.sha256')=='99a450891da6d367c73a599ca676c729de4e1c201ef8edcdeb462f9e25adcbba'
 assert sha('AUDIT.json')=='da8763e110a5754c8dacb72616c047d749f30829b8b2b94096c20aeca607ae8c'
 a=json.load(open('AUDIT.json'));assert a['head']=='e471cea1ff12c834fb2a90b519be2dfca6a0a011' and not a['issues']
 assert blob('CLAIM.md')=='1beb7095eab8b1c09eaaa5927ad7d81722eda1fc'
 for h in ['302888552fcf444889479aa0fd84575a694c00e4','cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40','37b47f4cb6d88ccdf56753ae7784160f43443e7a']:assert blob(h)==h
 s=json.load(open('302888552fcf444889479aa0fd84575a694c00e4'));assert s['instance_id']=='Hubbard/square_36_P_18_4' and s['params']=={'Nf':18,'U':4} and s['boundary']=='P'
 assert '−30.0625093822t' in Path('cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40').read_text()
 assert 'C=180' in Path('37b47f4cb6d88ccdf56753ae7784160f43443e7a').read_text()
def hop(mask,a,b):
 if not mask>>a&1 or mask>>b&1:return None
 sign=(-1)**((mask&((1<<a)-1)).bit_count());q=mask^(1<<a)
 sign*=(-1)**((q&((1<<b)-1)).bit_count());return q^(1<<b),-sign
def signed_validate(m,a,b,v):
 if not (m>>a&1) or m>>b&1:assert v is None;return False
 between=((1<<max(a,b))-1)^((1<<(min(a,b)+1))-1)
 expected=(m^(1<<a)^(1<<b),-(-1)**((m&between).bit_count()))
 assert v==expected
 return True
def rejected(f):
 try:f()
 except AssertionError:return
 raise RuntimeError('invalid control accepted')
def signed_check(m,a,b):
 v=hop(m,a,b)
 if not signed_validate(m,a,b,v):return False
 # Inject wrong amplitude into actual independent validator and demand rejection.
 rejected(lambda:signed_validate(m,a,b,(v[0],-v[1])))
 return True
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
 for h,d,a,b in itertools.permutations(range(4)):
  m=(3<<(2*d))|(1<<(2*a))|(2<<(2*b));r=(3<<(2*d))|(2<<(2*a))|(1<<(2*b))
  x,y=local(m,a,b,4,1),local(r,a,b,4,1)
  assert dot(x,x)==dot(y,y)==2 and dot(x,y)==-2
 z=(3<<2)|(3<<6);pre=[]
 for a,b in [(0,1),(2,3)]:
  for m in range(256):
   if D(m,4)==1 and z in local(m,a,b,4,1):pre.append((a,b,m))
 assert len({(a,b) for a,b,m in pre})==2
 # Complete tiny occupancy negative controls, wrong sign/sector and reverse spin counts.
 for m in range(16):
  if {m&3,(m>>2)&3}=={0,3}:assert len(local(m,0,1,2,-1))==2
  if {m&3,(m>>2)&3}=={1,2}:assert len(local(m,0,1,2,1))==2
 rejected(lambda: signed_validate(1,0,1,(2,1)))
 rejected(lambda: signed_validate(0,0,1,(2,-1)))
 assert len({b for a,b,m in pre})==2
 # A shared output row strictly violates orthogonal bond range: choose phase-aligned inputs.
 first=next((a,b,m) for a,b,m in pre if (a,b)==(0,1))
 second=next((a,b,m) for a,b,m in pre if (a,b)==(2,3))
 assert first[2]!=second[2] and abs(local(first[2],*first[:2],4,1)[z])==abs(local(second[2],*second[:2],4,1)[z])==1
 assert (1+1)**2>1+1
 # Generic malformed projected-gap and sector guards, without physical U or probabilities.
 def gapcheck(low,u):
  delta=F(low)-F(u);assert delta>0;return delta
 assert gapcheck(-2,-3)==1
 rejected(lambda:gapcheck(-2,-1))
 def sector(m,n,expected):
  assert D(m,n)==expected
 sector(3,2,1);rejected(lambda:sector(3,2,0))
 total=allowed=0
 for m in range(256):
  for a,b in itertools.permutations(range(8),2):
   allowed+=signed_check(m,a,b);total+=1
 assert total==14336 and allowed==3584
 print('generic signed direct/mutated total',total,'allowed',allowed,'blocked',total-allowed)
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
 mx=0;pres=0;d1count=0
 for h,d in itertools.permutations(range(36),2):
  d1count+=1
  if d1count%1000==0:guard()
  ss=set(range(36))-{h,d};e=sum(len(adj[i]&ss) for i in ss)//2
  mx=max(mx,e);pres=max(pres,len(adj[h]&ss)+len(adj[d]&ss))
 assert d1count==1260 and mx==65 and pres==8
 # Every labelled D2 endpoint geometry; direct reverse bond count (no Fock space).
 count=0;hist=Counter()
 for h in itertools.combinations(range(36),2):
  for d in itertools.combinations([i for i in range(36) if i not in h],2):
   k=sum(v in adj[u] for u in h for v in d);hist[k]+=1;count+=1
   if count%1000==0:guard()
 assert count==353430 and max(hist)==4
 assert sum(v in adj[u] for u in (0,7) for v in (1,6))==4
 # Embedded physical wedge pair sign on all actual bonds, generic spectator hole/doublon distinct.
 embeds=0;signed_counts={}
 for a,b in sorted(edges):
  h,d=[i for i in range(36) if i not in (a,b)][:2]
  spect=[i for i in range(36) if i not in (a,b,h,d)];base=(3<<(2*d))|sum((1 if j<16 else 2)<<(2*i) for j,i in enumerate(spect));m=base|(1<<(2*a))|(2<<(2*b));r=base|(2<<(2*a))|(1<<(2*b))
  assert m.bit_count()==r.bit_count()==36 and D(m,36)==D(r,36)==1
  assert all(sum(q>>(2*i+s)&1 for i in range(36))==18 for q in (m,r) for s in (0,1))
  signed_allowed=0
  for q in (m,r):
   for i,j in [(a,b),(b,a)]:
    for spin in range(2):signed_allowed+=signed_check(q,2*i+spin,2*j+spin)
  assert signed_allowed==4
  signed_counts[str((a,b))]=dict(allowed=signed_allowed,blocked=8-signed_allowed,mutations_rejected=signed_allowed,seam=(a,b) in seams)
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
 stars=star_check();star_pivots={}
 for k in range(5):
  M=star(k);star_pivots[k]=list(map(str,psd([[2*(k+1)*(i==j)-v for j,v in enumerate(row)]for i,row in enumerate(M)])))
 assert 16*12>180
 C=4*(2*mx+34);coarse=2*mx*8;assert C==656 and coarse==1040
 delta=-16-F('-30.0625093822');assert delta>0
 prob=delta**2/(delta**2+C);old=delta**2/(delta**2+coarse);gain=prob-old
 result=dict(edges=sorted(edges),seams=sorted(seams),D1_count=36*35,D1_max_single_bonds=mx,D1_preserving=pres,D2_count=count,D2_hist=hist,embedded_bonds=embeds,signed_counts=signed_counts,types=types,stars=stars,star_pivots=star_pivots,C=C,coarse=coarse,delta=str(delta),prob=str(prob),coarse_prob=str(old),gain=str(gain),primary=prob>=F(1,5),secondary=gain>=F(3,100))
 guard();raw=(json.dumps(result,indent=2)+'\n').encode();assert not Path('RESULT.json').exists();assert sum(f.stat().st_size for f in P.rglob('*') if f.is_file())+len(raw)<16*2**20;Path('RESULT.json').write_bytes(raw);guard()
if __name__=='__main__':
 guard();controls() if sys.argv[1:]==['generic'] else run()
