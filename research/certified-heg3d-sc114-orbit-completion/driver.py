from itertools import product,permutations
from collections import Counter
from pathlib import Path
import json,math
N=114;K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(t*t for t in q),*q))
idx={q:i for i,q in enumerate(k)};G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(o,p):
 a=[p[i]for i in o];mask=0;par=0
 for x in a:
  assert not (mask>>x)&1
  par^=(mask>>(x+1)).bit_count()&1;mask|=1<<x
 return tuple(sorted(a)),(-1)**par
P=Path('qmbl_sc_cid66_114/n114_c14_12k');old=[tuple(map(int,x.split()))for x in (P/'det_basis.txt').read_text().splitlines()];oldset=set(old)
ref=old[0];ch=[]
for p in G:
 a,z=act(ref,p);assert a==ref;ch.append(z)
seen=set();orbs=[];invalid=[]
for o in old:
 if o in seen:continue
 orb={}
 for p,c in zip(G,ch):
  a,z=act(o,p);orb.setdefault(a,set()).add(z*c)
 seen|=orb.keys()
 if any(len(v)!=1 for v in orb.values()):
  invalid.append(list(orb));continue
 orbs.append(dict(rep=o,entries=[(a,next(iter(z)))for a,z in orb.items()],orbit=len(orb),old=len(set(orb)&oldset),rank=sum(i%K>=N//2 for i in o)))
assert len(orbs)==170 and not invalid and len(seen)==12109 and len(seen-oldset)==108
assert sorted((o['orbit'],o['old'])for o in orbs if o['orbit']!=o['old'])==[(96,42),(96,42)]
from fractions import Fraction as F
import os,sys,subprocess,hashlib,time
tag=sys.argv[1];method=sys.argv[2];state=sys.argv[3]
assert tag in ('1','05')and method in ('cert_sc','independent_sc')and state in ('base','truncated')
assert hashlib.sha256((P/'det_basis.txt').read_bytes()).hexdigest()=='3fe16ab27d9674a8175118550485a4b2a2cf59d8f71aaefa43eabf0fe47fa35c'
cf=P/f'coefficients{tag}.txt'
assert hashlib.sha256(cf.read_bytes()).hexdigest()=={'1':'a2b86ee5840a257569d251fb9166c4a44ca49b3ac5e9409fbbacec561a6b01fd','05':'cddbba61cc883a7aa6341205aa5e9ab88daed4aa867619908b5bb17a0cce5a99'}[tag]
c=list(map(int,cf.read_text().split()));D=dict(zip(old,c));B={}
for orb in orbs:
 a=round(F(sum(s*D.get(x,0)for x,s in orb['entries']),orb['orbit']))
 for x,s in orb['entries']:B[x]=a*s
assert set(B)==seen
if state=='truncated':B={x:B[x]for x in old}
# Verify generator mismatch on original exact coefficients before projection.
pp=[idx[(k[i%K][1],k[i%K][0],k[i%K][2])]+K*(i//K)for i in range(2*K)];ch0=act(ref,pp)[1];missing=mismatch=0
for a,z in D.items():
 b,s=act(a,pp);missing+=b not in D;mismatch+=D.get(b,0)!=z*s*ch0
print('original asymmetry x/y swap',missing,mismatch,flush=True)
if state!='truncated':
 # Every complete orbit satisfies character consistency; check all closure by generators independent of representative signs.
 for perm in [(1,0,2),(0,2,1)]:
  p0=[idx[tuple(x[j]for j in perm)]for x in k];p=[p0[i%K]+K*(i//K)for i in range(2*K)]
  c0=act(ref,p)[1]
  for a,z in B.items():
   b,s=act(a,p);assert B[b]==z*s*c0
 for axis in range(3):
  p0=[idx[tuple(-x[j]if j==axis else x[j]for j in range(3))]for x in k];p=[p0[i%K]+K*(i//K)for i in range(2*K)]
  c0=act(ref,p)[1]
  for a,z in B.items():
   b,s=act(a,p);assert B[b]==z*s*c0
 p=[i%K+K*(1-i//K)for i in range(2*K)];c0=act(ref,p)[1]
 for a,z in B.items():
  b,s=act(a,p);assert B[b]==z*s*c0
assert len(B)=={'base':12109,'truncated':12001}[state]
basis=old+sorted(set(B)-oldset);assert len(basis)==len(B)
assert all(abs(a)<=10**12 for a in B.values())
def mem(name,data):
 f=os.memfd_create(name);assert os.write(f,data)==len(data);os.lseek(f,0,0);return f
a=mem('basis',('\n'.join(' '.join(map(str,x))for x in basis)+'\n').encode());b=mem('amp',('\n'.join(str(B[x])for x in basis)+'\n').encode())
# Run existing prior exact audited engine (source in prior archive), no write to disk.
assert hashlib.sha256(Path('qmbl_sc_cid66_114/'+method+'.cpp').read_bytes()).hexdigest()=={'cert_sc':'0e79437420499a0d620748318811d07642804be1978fa8be372f617362522d72','independent_sc':'99eabe6103f90e54222d5561f8ed2d5859498ecd84247ac680c2b3f002197d54'}[method]
t=time.monotonic()
r=subprocess.run(['qmbl_sc_cid66_114/'+method,'14',f'/proc/self/fd/{a}',f'/proc/self/fd/{b}','114'],pass_fds=(a,b),capture_output=True,text=True);assert r.returncode==0,r.stderr
dim,Z,T=map(int,r.stdout.splitlines()[0].split());assert dim==len(B) and Z==sum(z*z for z in B.values()) and T==sum(z*z*sum(sum(v*v for v in k[i%K])for i in o)for o,z in B.items())
print('elapsed',time.monotonic()-t,'method',method,'tag',tag,'state',state,flush=True)
print(r.stdout,end='')
