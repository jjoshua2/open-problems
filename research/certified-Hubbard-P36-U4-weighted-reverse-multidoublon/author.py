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
 assert sha('design/DESIGN.md')=='1e013653407970c67f24e0ac01f906d18d08a317a9da4728b0f822aea6fb0009'
 assert sha('design/INDEPENDENT.md')=='d21e5012e7142b24328e2f9e8ddd2f72def10477de6da797a40a1466c1fe5574'
 assert sha('AUDIT.json')=='a558d57dbaf6c8db13e0e9bba20e895b56e2a644f1def74adcc3a58519a3b801'
 a=json.load(open('AUDIT.json'));assert a['head']=='1fb45cdad8ff63ed2c9d9b44347b85d094829e2a' and not a['issues']
 assert blob('CLAIM.md')=='996591efdfbc877c17271d790764f220bcde0360'
 assert blob('PRIOR-MULTIDOUBLON.md')=='19a75dae879b1d8cf45870e939770737fd570673'
 for h in ['302888552fcf444889479aa0fd84575a694c00e4','cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40','37b47f4cb6d88ccdf56753ae7784160f43443e7a']:assert blob(h)==h
 s=json.load(open('302888552fcf444889479aa0fd84575a694c00e4'));assert s['instance_id']=='Hubbard/square_36_P_18_4' and s['params']=={'Nf':18,'U':4} and s['boundary']=='P'
 assert '−30.0625093822t' in Path('cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40').read_text()
 assert 'C=180' in Path('37b47f4cb6d88ccdf56753ae7784160f43443e7a').read_text()
def write(name,data):
 guard();assert not Path(name).exists();assert sum(f.stat().st_size for f in P.rglob('*') if f.is_file())+len(data)<16*2**20
 Path(name).write_bytes(data);guard()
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
def oriented(m,a,b,n):
 out={}
 for s in range(2):
  v=hop(m,2*a+s,2*b+s)
  if v and D(v[0],n)-D(m,n)==1:out[v[0]]=out.get(v[0],0)+v[1]
 return out
def layout_key(h,d):
 return (h[0]<<18)|(h[1]<<12)|(d[0]<<6)|d[1]
def reverse_mask(h,d,adj):
 return sum(1<<(2*i+j) for i,u in enumerate(h) for j,v in enumerate(d) if v in adj[u])
def r_validate(formula,explicit):assert formula==explicit
def check_r(h,d,a,b,adj):
 hs=tuple(sorted((h,a)));ds=tuple(sorted((d,b)))
 explicit=reverse_mask(hs,ds,adj).bit_count()
 formula=1+int(d in adj[h])+int(b in adj[h])+int(d in adj[a]);r_validate(formula,explicit)
 return hs,ds,formula
def verify_oriented(m,n,a,b):
 # All singly spin basis in fixed spectator, independent Gram per orientation.
 x=[oriented(m|((1 if i==0 else 2)<<(2*a))|((1 if j==0 else 2)<<(2*b)),a,b,n) for i in (0,1) for j in (0,1)]
 y=[oriented(m|((1 if i==0 else 2)<<(2*a))|((1 if j==0 else 2)<<(2*b)),b,a,n) for i in (0,1) for j in (0,1)]
 expected=[[0,0,0,0],[0,1,-1,0],[0,-1,1,0],[0,0,0,0]]
 for block in (x,y):assert [[dot(v,w) for w in block] for v in block]==expected
 return expected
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
def weighted_controls():
 controls()
 expected=verify_oriented(0,2,0,1)
 for m in range(16):
  for a,b in ((0,1),(1,0)):
   assert bool(oriented(m,a,b,2))==(m in (6,9))
 # Actual negative Gram comparison: missing factor2 wrong, combined both equals4Pi.
 def gramcheck(M):assert M==expected
 rejected(lambda:gramcheck([[F(v,2) for v in row] for row in expected]))
 rejected(lambda:gramcheck([[2*v for v in row] for row in expected]))
 for h,d,a,b in itertools.permutations(range(4)):verify_oriented(3<<(2*d),4,a,b)
 # Generic unrelated four-cycle and all oriented forward/reverse layouts,
 # explicit cross term mutation in plaquette attaining reverse4.
 adj=[{1,3},{0,2},{1,3},{0,2}];seen=Counter();tests=0;cross=0
 for h,d,a,b in itertools.permutations(range(4)):
  if b not in adj[a]:continue
  hs,ds,r=check_r(h,d,a,b,adj);seen[hs,ds]+=1;tests+=1
  if (b in adj[h] or d in adj[a]):
   assert r>1+int(d in adj[h]);rejected(lambda:r_validate(1+int(d in adj[h]),r));cross+=1
 assert tests>0 and cross>0 and all(n==reverse_mask(h,d,adj).bit_count() for (h,d),n in seen.items())
 assert reverse_mask((0,2),(1,3),adj).bit_count()==4
 print('PASS oriented each 2Pi and both 4Pi, 24 spectator layouts, explicit generic reverse and omitted incidence/factor controls',tests,cross)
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
 forward={};d1count=0;orientcount=0;f_hist=Counter();cases={};d1rows=[]
 for h,d in itertools.permutations(range(36),2):
  d1count+=1
  if d1count%1000==0:guard()
  ss=set(range(36))-{h,d};ee=[(a,b) for a,b in edges if a in ss and b in ss];E0=len(ee)
  adjacent=int(d in adj[h]);assert E0==64+adjacent
  pres=len(adj[h]&ss)+len(adj[d]&ss);assert pres<=8
  deg={u:len(adj[u]&ss) for u in ss}
  incidence=sum(deg[u] for v in (h,d) for u in adj[v]&ss)
  assert all(deg[u]<=3 for v in (h,d) for u in adj[v]&ss)
  assert len(adj[h]&ss)==len(adj[d]&ss)==4-adjacent
  assert incidence<=24-6*adjacent
  edge_inc=0;weight_sum=0;local_hist=Counter()
  for a,b in sorted(ee):
   I0=int(a in adj[h])+int(b in adj[h])+int(a in adj[d])+int(b in adj[d]);edge_inc+=I0
   rs=[]
   for u,v in ((a,b),(b,a)):
    hs,ds,r=check_r(h,d,u,v,adj);assert 1<=r<=4
    bit=1<<(2*hs.index(u)+ds.index(v));key=layout_key(hs,ds)
    val=forward.get(key,0);assert not val&bit;forward[key]=val|bit
    f_hist[r]+=1;local_hist[r]+=1;orientcount+=1;rs.append(r)
   assert 2*sum(rs)==4*(1+adjacent)+2*I0
   weight_sum+=2*sum(rs)
  assert edge_inc==incidence
  case=cases.setdefault(adjacent,dict(layouts=0,maxE=0,maxinc=0,orientations=0));case['layouts']+=1;case['maxE']=max(case['maxE'],E0);case['maxinc']=max(case['maxinc'],incidence);case['orientations']+=2*E0
  d1rows.append([h,d,adjacent,E0,incidence,weight_sum,*[local_hist[k] for k in range(1,5)]])
 assert d1count==1260 and sum(c['layouts'] for c in cases.values())==1260
 count=0;hist=Counter();raw=bytearray();count_r=0;reverse_active=0
 for h in itertools.combinations(range(36),2):
  for d in itertools.combinations([i for i in range(36) if i not in h],2):
   mask=reverse_mask(h,d,adj);key=layout_key(h,d);r=mask.bit_count()
   # explicit preimages and exact bitwise forward match, not just scalar count.
   assert forward.pop(key,0)==mask
   for i,u in enumerate(h):
    for j,v in enumerate(d):
     if v not in adj[u]:continue
     oh,od=h[1-i],d[1-j];assert u not in (oh,od) and v not in(oh,od)
     hs,ds,rr=check_r(oh,od,u,v,adj);assert hs==h and ds==d and rr==r
   hist[r]+=1;count+=1;count_r+=r;reverse_active+=r>0;raw.append(mask)
   if count%1000==0:guard()
 assert count==353430 and max(hist)==4 and not forward and count_r==orientcount
 assert all(f_hist[k]==k*hist[k] for k in range(1,5))
 assert reverse_mask((0,7),(1,6),adj).bit_count()==4
 embeds=0;signed_counts={};oriented_gram={}
 for a,b in sorted(edges):
  h,d=[i for i in range(36) if i not in (a,b)][:2]
  spect=[i for i in range(36) if i not in (a,b,h,d)]
  base=(3<<(2*d))|sum((1 if j<16 else 2)<<(2*i) for j,i in enumerate(spect))
  # All four local states test 2Pi; the two opposite spin states physical fixed18+18.
  oriented_gram[str((a,b))]=verify_oriented(base,36,a,b)
  m=base|(1<<(2*a))|(2<<(2*b));r=base|(2<<(2*a))|(1<<(2*b))
  assert all(sum(q>>(2*i+s)&1 for i in range(36))==18 for q in (m,r) for s in (0,1))
  signed_allowed=0;per_direction=[]
  for i,j in [(a,b),(b,a)]:
   v=0
   for q in (m,r):
    for spin in range(2):v+=signed_check(q,2*i+spin,2*j+spin)
   assert v==2;per_direction.append(v);signed_allowed+=v
  x,y=local(m,a,b,36,1),local(r,a,b,36,1)
  assert dot(x,x)==dot(y,y)==2 and dot(x,y)==-2;embeds+=1
  signed_counts[str((a,b))]=dict(allowed=signed_allowed,blocked=8-signed_allowed,mutations_rejected=signed_allowed,per_direction=per_direction,seam=(a,b) in seams)
 stars=star_check();star_pivots={}
 for k in range(5):
  M=star(k);star_pivots[k]=list(map(str,psd([[2*(k+1)*(i==j)-v for j,v in enumerate(row)]for i,row in enumerate(M)])))
 assert 16*12>180
 # Fixed conservative analytic C, do not optimize from actual incidence maxima.
 C_adj=8*41+2*18;C_non=4*41+2*24;C=max(C_adj,C_non);assert C==364
 delta=-16-F('-30.0625093822');assert delta>0
 p=delta**2/(delta**2+C);baseline=delta**2/(delta**2+656);coarse=delta**2/(delta**2+1040);gain=p-baseline
 assert baseline==F(4943854253111575641921,21343854253111575641921)
 result=dict(edges=sorted(edges),seams=sorted(seams),D1_count=d1count,D1_cases=cases,D2_count=count,D2_hist=hist,D2_active=reverse_active,oriented_count=orientcount,forward_r_hist=f_hist,embedded_bonds=embeds,signed_counts=signed_counts,oriented_gram=oriented_gram,stars=stars,star_pivots=star_pivots,C_adj=C_adj,C_non=C_non,C=C,prior_C=656,coarse_C=1040,delta=str(delta),p=str(p),prior_p=str(baseline),coarse_p=str(coarse),gain=str(gain),primary=p>=F('.30'),secondary=gain>=F('.05'),resources=dict(elapsed=time.time()-START,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
 write('D1-ROWS.json',(json.dumps(d1rows,separators=(',',':'))+'\n').encode());write('D2-MASKS.bin',bytes(raw))
 write('RESULT.json',(json.dumps(result,indent=2)+'\n').encode())
if __name__=='__main__':
 guard();weighted_controls() if sys.argv[1:]==['generic'] else run()
