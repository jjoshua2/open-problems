from pathlib import Path
import hashlib,struct,math,json,re
from fractions import Fraction as F
p=Path('/tmp/p36_cone_dual');old=Path('/tmp/p36_cone_kelley');structure=Path('/tmp/p36_cone')
def sha(a):return hashlib.sha256(a.read_bytes()).hexdigest()
assert (p/'master.tsv').read_bytes()==(old/'iter18-master.tsv').read_bytes()
assert sha(p/'master.tsv')=='267eb96bf2f81ba9a16e0cbb0891aa7958db528464b91c5c280a0d7333ab2e2e'
B=[tuple(map(int,l.split())) for l in (p/'master.tsv').read_text().splitlines()]
assert len(B)==1277 and len(set(B))==1277 and all(len(r)==57 for r in B)
provenance=[]
for name in ['initial.tsv']+[f'iter{i:02d}-cuts.tsv' for i in range(1,18)]:
 for line in (old/name).read_text().splitlines():
  f=line.split();e,h=map(int,f[:2]);w=f[2];r=tuple(map(int,f[3:]))
  assert len(r)==57
  provenance.append((name,e,h,w,r))
assert len(provenance)==len(B) and all(r[-1]==b for r,b in zip(provenance,B))
print('1277 complete master vectors correspond byte-identical prior independently verified Kelley chronological cuts')
# Independent exact profile-free proof; only frozen native dual-proposal values.
a=(p/'native.bin').read_bytes();assert len(a)==1333*8
x=struct.unpack('<1333d',a);assert all(map(math.isfinite,x))
def roundclip(v):
 f=max(F.from_float(v),0)*2**48
 n,r=divmod(f.numerator,f.denominator)
 return n+(2*r>=f.denominator)
w=list(map(int,(p/'weights.txt').read_text().split()))
assert len(w)==1277 and list(map(roundclip,x[:1277]))==w
assert min(w)>=0 and max(w)<=2**48 and sum(w)>0
assert sha(p/'weights.txt')=='6568359b2c0b8ba9b425a6a69e78088afc5cc660e53d43f53648a5dfa8c13424'
support=[i for i,a in enumerate(w) if a]
assert support==[57,391,603,701,807,975] and len(support)==6
print('all1277 clipped nearest ties-away weights exactly reconstructed; support',support,'sumw',sum(w))
# Direct active signed-cut construction, independent from solver and using earlier exact audited full envelope.
deg=(1,4,4,4,10,4,4,4,1)
hist=[tuple(map(int,l.split())) for l in (structure/'histograms.tsv').read_text().splitlines()]
assert len(hist)==54964
motifs=[]
for l in (structure/'envelope.tsv').read_text().splitlines():
 row=list(map(int,l.split()));x0,y0,u0,v0,nt,sg,n=row[:7]
 table=row[7:];assert len(table)==n
 shells=sorted(set((x0,y0,u0,v0)))
 stride=[];size=1
 for j in shells:stride.append(size);size*=deg[j+4]+1
 assert size==n
 motifs.append(((x0,y0,u0,v0),shells,stride,table))
assert len(motifs)==429
# Every supporting cut proved valid: W_h(c)<=B(c) for all c (−|z|≤−sign*z);
# independently reconstruct B from exact original active signs AND verify equality at original q.
lines=(p/'support.tsv').read_text().splitlines()
assert len(lines)==6
for line,i in zip(lines,support):
 z=line.split();assert int(z[0])==i and int(z[1])==w[i]
 name,e,h,oldval,row=provenance[i]
 assert (z[2],int(z[3]),int(z[4]),z[5])==(name,e,h,oldval) and tuple(map(int,z[6:]))==row
 assert (e,h)==(-28,54963) and name.startswith('iter') and name.endswith('-cuts.tsv')
 q=list(map(int,(old/name.replace('-cuts.tsv','-q.txt')).read_text().split()))
 assert len(q)==57 and q[0]==2**40
 E,*hvec=hist[h];assert E==e and sum(hvec)==18 and sum((j-4)*a for j,a in enumerate(hvec))==e
 b=[0]*57;b[e+28]=360*e+10764
 for j,o in enumerate(hvec):
  for k,d in enumerate(deg):
   if o and d>hvec[k]:
    b[e+k-j+28]-=10*o*(d-hvec[k])
 diagonal=sum(t*v for t,v in zip(b,q))
 exact=diagonal
 for (x0,y0,u0,v0),shells,stride,table in motifs:
  n=table[sum(hvec[j+4]*s for j,s in zip(shells,stride))]
  if not n:continue
  a,b0,c,d=(e+u0-x0+28,e+v0-y0+28,e+v0-x0+28,e+u0-y0+28)
  z=q[a]+q[b0]-q[c]-q[d]
  exact-=10*n*abs(z)
  f=10*n*(1 if z>=0 else -1)
  b[a]-=f;b[b0]-=f;b[c]+=f;b[d]+=f
 assert tuple(b)==row and sum(t*v for t,v in zip(b,q))==exact==int(oldval)
 print('support signed cut',i,'from',name,'h',h,'E',e,'exact W',exact,'weight',w[i])
# Exact weighted bound (using independent Fraction summation over support).
S=[sum(w[i]*B[i][j] for i in support) for j in range(57)]
# Direct exact box maximization; includes fixed c0=1.
rhs=F(S[0])+sum((F(s,2**30) if s<0 else F(s*2**20)) for s in S[1:])
N=rhs*(2**30);assert N.denominator==1;N=int(N)
D=180*2**30*sum(w)
bound=F(N,D)
assert N==-319156415404358545264613712 and D==54401661882658699408834560 and bound<0
r=json.loads((p/'exact-receipt.json').read_text())
assert list(map(int,r['S']))==S and int(r['numerator'])==N and int(r['denominator'])==D
assert F(r['bound_fraction'])==bound and int(r['sumw'])==sum(w)
assert r['nonzero_weights']==6 and int(r['max_weight'])==max(w) and int(r['min_weight'])==min(w)
print('S',S,'N',N,'D',D,'reduced bound',bound, 'approx',float(bound))
# Native guard is provenance only; exact proof independent of optimum.
rec=json.loads((p/'solver-receipt.json').read_text())
assert rec['native_sha']==sha(p/'native.bin') and rec['length']==1333 and rec['finite']
assert rec['guard'] and rec['fallback']==[] and rec['run_status']=='HighsStatus.kOk' and rec['model_status']=='HighsModelStatus.kOptimal'
assert rec['counters']=={'simplex_iteration_count':314,'ipm_iteration_count':0,'crossover_iteration_count':0}
opts=rec['options'];assert opts['solver']=='simplex' and opts['simplex_strategy']==1 and opts['presolve']=='off' and opts['ipm_iteration_limit']==0 and opts['run_crossover']=='off' and opts['threads']==1
log=(p/'solver.log').read_text()
assert 'Using EKK dual simplex solver' in log and not re.search(r'IPX model|IPX version|Interior point solve|Running crossover as requested|Starting crossover|Using EKK primal simplex|FORBIDDEN_METHOD_INTERRUPT',log,re.I)
mon=json.loads((p/'monitor-receipt.json').read_text());assert mon['stop_reason'] is None and mon['exit']==0
print('solver provenance guard matches, resource',mon)
print('EXACT RESTRICTED OBSTRUCTION PASS; no new solver/profile')
