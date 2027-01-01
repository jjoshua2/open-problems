"""General half-filled bipartite Hubbard operator theorem, exact generic controls and optional P36 arithmetic only."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
from itertools import product,permutations
import hashlib,json,time,resource,os,sys
P=Path('.');START=int((P/'START_EPOCH.txt').read_text());DUE=START+300
def req(x,m):
 if not x:raise ValueError(m)
def guard(extra=0):
 req(time.time()<DUE-5,'wall');req(os.sched_getaffinity(0)=={2} and resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024,'CPU/AS/RSS')
 s=sum(f.stat().st_size for f in P.rglob('*') if f.is_file());req(s+extra<16*2**20,'scratch');return s
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def save(p,x):
 req(not Path(p).exists(),'immutable output');raw=(json.dumps(x,default=str,indent=2,sort_keys=True)+'\n').encode();guard(len(raw));Path(p).write_bytes(raw);guard()
def auth():
 req(sha('design/DESIGN.md')=='4d2e60695955586024800540a2eeaacc8e5f84c13f72c4536126982981d11b13' and sha('design/INDEPENDENT.md')=='3c2f169d5aa7f268efc2a3f90451edc18acf3e9513d251d9dfe2319041e0224e','design')
 req(sha('design/FINAL.sha256')=='362c40aef919b096ad12b7c50d947b89cdc20da8ae9d65d598af6430b115f83e','prior design manifest')
 req(sha('AUDIT.json')=='9862d4b718b9288f8e3317552ecf6a4c1b8a6b1c57ed6c97e24601b2b2a23c2b' and blob('CLAIM.md')=='59efc498862615f2635ca4c2dd8c5c79d26b74c2','actual claim')
 req(blob('OWNER-ACTIVE-CLAIM.md')=='368939fa060f8c0817ef28fa2c25c9caaea6b5d8','distinct owner claim')
 a=json.load(open('AUDIT.json'));req(a['head']=='d53a38dde02f8f60e0800f406b70d79a8f8c32b9' and not a['issues'],'audit')
 req(Path('INDEX.txt').read_text().splitlines()==['d53a38dde02f8f60e0800f406b70d79a8f8c32b9','dced9f529110b38664d65bfb7e3d6cea4cd42b8a'],'index')
 for f in Path('design/sources').iterdir():req(blob(f)==f.name,'prior blob '+f.name)
 for u,h in [(2,'1c47fa790fd124792a7ecf2c6bc18647e31ad052'),(4,'302888552fcf444889479aa0fd84575a694c00e4')]:
  f=f'U{u}-main.json';g=f'U{u}-pin.json'
  req(blob(f)==blob(g)==h and Path(f).read_bytes()==Path(g).read_bytes()==(Path('design/sources')/h).read_bytes(),'literal source twins')
  s=json.load(open(f));req(s['instance_id']==f'Hubbard/square_36_P_18_{u}' and s['boundary']=='P' and s['params']=={'Nf':18,'U':u},'matched source')
 req('−41.849568t' in Path('design/sources/18ab5c5d08dbb869bc687c642370ba7d0d013ccd').read_text(),'U2 lower exact')
 req('−30.0625093822t' in Path('design/sources/cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40').read_text(),'U4 upper exact')
def occ(m,n):return [(m>>(2*i))&3 for i in range(n)]
def D(m,n):return occ(m,n).count(3)
def hop(m,a,b):
 if not (m>>a&1) or m>>b&1:return None
 sign=(-1)**((m&((1<<a)-1)).bit_count());q=m^(1<<a)
 sign*=(-1)**((q&((1<<b)-1)).bit_count());return q^(1<<b),-sign
def direct(m,a,b):
 if not (m>>a&1) or m>>b&1:return None
 between=range(min(a,b)+1,max(a,b));return m^(1<<a)^(1<<b),-(-1)**sum(m>>i&1 for i in between)
def reject(f):
 try:f()
 except (ValueError,AssertionError):return
 raise ValueError('mutation accepted')
def compare(a,b):req(a==b,'literal mutation')
def channel(m,n,a,b,delta=1):
 out=Counter()
 for s in (0,1):
  v=hop(m,2*a+s,2*b+s)
  if v and D(v[0],n)-D(m,n)==delta:out[v[0]]+=v[1]
 return dict(out)
def dot(a,b):return sum(x*b.get(k,0) for k,x in a.items())
def wedge_gram(base,n,a,b):
 Ms=[base|(u<<(2*a))|(v<<(2*b)) for u,v in product((1,2),repeat=2)]
 target=[[0,0,0,0],[0,1,-1,0],[0,-1,1,0],[0,0,0,0]]
 for i,j in ((a,b),(b,a)):
  v=[channel(m,n,i,j) for m in Ms];compare([[dot(x,y) for y in v]for x in v],target)
 # Distinct orientation output support; sum fourfold projector.
 al=[channel(m,n,a,b) for m in Ms];ar=[channel(m,n,b,a) for m in Ms]
 req(not (set().union(*(x.keys() for x in al))&set().union(*(x.keys() for x in ar))),'orientation support')
 reject(lambda:compare([[F(x,2) for x in row]for row in target],target))
 return target
def gauge(m,parts,bad=False):
 factors=[]
 for i,a in enumerate(occ(m,len(parts))):
  factors.append(1 if ((a==3) if parts[i]==0 else (a!=0)) else -1)
 return (-1)**factors.count(-1)
def star(k):
 n=1<<(k+1);M=[[0]*n for _ in range(n)]
 for m in range(n):
  for j in range(1,k+1):
   if (m&1)!=(m>>j&1):M[m][m]+=2;M[m^(1|(1<<j))][m]-=2
 return M
def psd(M):
 R=[[F(x) for x in row] for row in M];p=[]
 for i in range(len(R)):
  a=R[i][i];req(a>=0,'negative pivot');p.append(a)
  if not a:req(all(R[j][i]==0 for j in range(i,len(R))),'zero pivot row');continue
  for j in range(i+1,len(R)):
   for k in range(i+1,j+1):R[j][k]=R[k][j]=R[j][k]-R[j][i]*R[k][i]/a
 return p
def star_controls():
 out=[]
 for k in range(5):
  M=star(k);p=psd([[2*(k+1)*(i==j)-v for j,v in enumerate(row)]for i,row in enumerate(M)])
  out.append([k,len(p),sum(x>0 for x in p),[str(x) for x in p]])
 M=star(4);reject(lambda:psd([[F(999,100)*(i==j)-v for j,v in enumerate(row)]for i,row in enumerate(M)]))
 return out
def generic_graph(n,edges,parts):
 req(all(parts[a]!=parts[b] for a,b in edges),'bipartite fixture')
 z=max(sum(i in e for e in edges) for i in range(n));allowed=Counter();blocked=0;shared=False;row_max={}
 # Generic toy only <=6 sites; not physical P36. Include all half-filled spin populations.
 for m in range(1<<(2*n)):
  if m.bit_count()!=n:continue
  d=D(m,n);counts=Counter();reverseout=Counter()
  for i,j in edges:
   for a,b in ((i,j),(j,i)):
    for spin in (0,1):
     u,v=2*a+spin,2*b+spin;x=hop(m,u,v);compare(x,direct(m,u,v))
     if not x:blocked+=1;continue
     q,s=x;reject(lambda:compare((q,-s),direct(m,u,v)));dd=D(q,n)-d;req(dd in (-1,0,1),'D hop')
     flip=gauge(m,parts)*gauge(q,parts)
     req(flip==(-1 if dd==0 else 1),'onsite sign gauge')
     req((-1)**(D(q,n)+d)==(1 if dd==0 else -1),'D parity sign')
     allowed[dd]+=1;counts[dd]+=1
  req(counts[0]<=2*z*d and counts[1]<=z*n and counts[-1]<=2*z*d,'coarse row controls')
  # Each increasing orientation creates charges on two singles; each reverse pair removes adjacency once.
  layout=occ(m,n);holes={i for i,x in enumerate(layout) if x==0};doubles={i for i,x in enumerate(layout) if x==3}
  rev=sum((a in holes and b in doubles) or (b in holes and a in doubles) for a,b in edges)
  req(rev<=z*d and counts[-1]==2*rev,'reverse spin count')
  if rev>1:shared=True
  k=[sum(i in e and all(layout[j] in (1,2) for j in e) for e in edges) for i in range(n) if layout[i] in(1,2)]
  req(sum(x+1 for x in k)<=(z+1)*(n-2*d),'single incidence bound')
 return dict(n=n,z=z,allowed=dict(allowed),blocked=blocked,shared_reverse=shared)
def dimer_controls():
 # Two-site covalent singlet and ionic pair exact unnormalized basis; both norms2.
 cov={9:1,6:-1};ion={3:1,12:1}
 def K(v,edges,n):
  out=Counter()
  for m,c in v.items():
   for a,b in edges:
    for i,j in ((a,b),(b,a)):
     for s in (0,1):
      x=hop(m,2*i+s,2*j+s)
      if x:out[x[0]]+=c*x[1]
  return out
 g=dot(cov,cov);req(g==dot(ion,ion)==2,'dimer norms')
 req(dot(cov,K(cov,[(0,1)],2))==dot(ion,K(ion,[(0,1)],2))==0,'dimer diagonal')
 req(abs(dot(cov,K(ion,[(0,1)],2)))==4,'dimer normalized offdiag magnitude2')
 req(dot(cov,ion)==0,'orthogonal charge')
 # Product with arbitrary exact amplitudes, pair charge fixed, inter-dimer expectation zero.
 local=Counter(cov);local.update(ion);v={a|(b<<4):x*y for a,x in local.items() for b,y in local.items()}
 req(all((m&15).bit_count()==2 and (m>>4).bit_count()==2 for m in v),'fixed pair particle number')
 req(dot(v,K(v,[(1,2)],4))==0,'inter-dimer hop expectation')
 # c positivity for finite U via rationalized c=4/(sqrt(U²+16)+U), c<=1; exact toy roots from U=3.
 U=F(3);e=(U-5)/2;req(e*(e-U)==4 and e<0 and -e/2<=1,'exact dimer characteristic')
def symbolic_controls():
 # Uniform all z proof: for c<=1 and z>=1, 2z alpha/c=c/[16(z+1)]<=1/32,
 # and 4 sqrt(C alpha)/c=1/sqrt2 <=3/4 by exact squaring.
 req(F(1,2)<=F(3,4)**2 and F(3,4)+F(1,32)==F(25,32)<1,'uniform margin')
 # Toy generic recurrence last link (M=3), exact p values; base5 separate.
 p=[F(1,125),F(1,25),F(1,5),F(1)]
 for m in range(3):
  req(4*p[m]<=p[m+1]-p[m] and p[m]<=p[m+1]/4 and p[m]<=p[m+1]/5,'exact projected recurrence')
 req(p[0]==F(1,5**3),'base5');reject(lambda:req(4*p[1]<=p[2]-p[1]-F(1,100),'mutated outside norm'))
 def validlink(m,M):req(0<=m<M,'last valid link')
 validlink(2,3);reject(lambda:validlink(3,3))
 # Generic sign and monotone fraction endpoint controls not physical P36.
 def frac(Ubar,L2,z):
  req(Ubar<0 and Ubar>=L2,'negative energy ordered');d=(Ubar-L2)/2;req(d>=0 and -Ubar+4*d>0,'positive denominator')
  return 1-2*z*d/(-Ubar+4*d)
 req(frac(F(-4),F(-5),2)==F(2,3),'toy kinetic ratio');reject(lambda:frac(F(1),F(-5),2));reject(lambda:frac(F(-5),F(-4),2))
def generic():
 auth();guard();local=wedge_gram(0,2,0,1)
 for m in range(16):
  for a,b in [(0,2),(2,0),(1,3),(3,1)]:
   x=hop(m,a,b);compare(x,direct(m,a,b))
   if x:reject(lambda:compare((x[0],-x[1]),direct(m,a,b)))
 for h,d,a,b in permutations(range(4)):wedge_gram(3<<(2*d),4,a,b)
 # Two-site and arbitrary unrelated small bipartite graphs, path4, cycle4, nonuniform6.
 cases=[generic_graph(2,[(0,1)],[0,1]),generic_graph(4,[(0,1),(1,2),(2,3)],[0,1,0,1]),generic_graph(4,[(0,1),(1,2),(2,3),(3,0)],[0,1,0,1]),generic_graph(6,[(0,1),(1,2),(2,3),(3,4),(4,5),(0,3)],[0,1,0,1,0,1])]
 req(any(x['shared_reverse'] for x in cases),'generic shared channels')
 # Explicit unrelated cycle output: two holes and two doubles have four distinct
 # oriented channels, each reverse spin returns true corresponding parent vector.
 out=(3<<2)|(3<<6);parents=set()
 for h,d in product((0,2),(1,3)):
  for spin in (0,1):
   v=hop(out,2*d+spin,2*h+spin);req(v is not None,'reverse allowed')
   m,sg=v;req(D(m,4)==1 and channel(m,4,h,d).get(out)==sg,'exact shared output inverse')
   parents.add(m)
 req(len(parents)==8,'eight spin preimages, four charge channels')
 reject(lambda:generic_graph(2,[(0,1)],[0,0]))
 dimer_controls();symbolic_controls();stars=star_controls()
 save('GENERIC.json',dict(local_2Pi=local,spectator_cases=24,graph_controls=cases,stars=stars,dimer='PASS matrix and fixed pair charge',symbolic='PASS uniform margin, base4/base5 recursion, last link, malformed finite ratio',scope='generic unrelated only'))
def target():
 auth();guard();req('APPROVED-FIXED-THEOREM' in Path('REVIEW-AUTHORIZATION.txt').read_text() and sha('PRELOCK.sha256') in Path('REVIEW-AUTHORIZATION.txt').read_text(),'authorization')
 # Fixed symbolic theorem coefficient checks, not a physical graph enumeration.
 c2=2*(2+1);old2=2*2**2;c4=4*(4+1);old4=2*4**2
 ratio2=F(old2,c2);ratio4=F(old4,c4);req(ratio2==F(4,3) and ratio4==F(8,5) and ratio4>=F(3,2),'fixed rate improvement')
 # Optional physical P36 arithmetic ONLY, previously independently certified source endpoints.
 L2=F('-41.849568');Ubar=F('-30.0625093822');req(L2<Ubar<0,'matched endpoints')
 dmax=(Ubar-L2)/2;den=-Ubar+4*dmax;req(dmax>=0 and den>0,'positive denominator')
 f=1-8*dmax/den
 case=dict(C_formula='z(z+1)',coarse='2z^2',alpha='c^2/(32z(z+1))',base4='p(D<=m)<=4^(-(floor(alpha N)-m))',base5='same coefficient, nested projector gives base5 separately',ratio2=str(ratio2),ratio4=str(ratio4),primary=ratio4>=F(3,2),uniform_margin='25c/32<c',sign_gauge='both preserving/change expectations nonpositive',scope='balanced or total absolute fixed-N ground block; fixed finite U and uniform max degree; no phase',finite_P36=dict(L2=str(L2),U4bar=str(Ubar),dmax=str(dmax),den=str(den),f_change_lower=str(f),material=f>=F('.10')),resources=dict(elapsed=time.time()-START,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,scratch=guard()))
 save('RESULT.json',case)
if __name__=='__main__':
 guard()
 if sys.argv[1:]==['generic']:generic()
 elif sys.argv[1:]==['target']:target()
 else:raise ValueError('mode')
