from itertools import product,permutations
from collections import Counter
from pathlib import Path
import json,math
N=54;K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(t*t for t in q),*q))
idx={q:i for i,q in enumerate(k)};G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(o,p):
 a=[p[i]for i in o];return tuple(sorted(a)),(-1)**sum(x>y for i,x in enumerate(a)for y in a[i+1:])
P=Path('qmbl_sc_cid38_54/n54_c14_12k');old=[tuple(map(int,x.split()))for x in (P/'det_basis.txt').read_text().splitlines()];oldset=set(old)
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
assert len(orbs)==192 and not invalid and len(seen)==12123 and len(seen-oldset)==122
assert sorted((o['orbit'],o['old'])for o in orbs if o['orbit']!=o['old'])==[(24,12),(48,10),(48,24),(96,48)]
from fractions import Fraction as F
import os,sys,subprocess,hashlib,time
tag=sys.argv[1];method=sys.argv[2];state=sys.argv[3]
assert tag in ('1','05')and method in ('cert_sc','independent_sc')and state in ('projected','base','truncated')
assert hashlib.sha256((P/'det_basis.txt').read_bytes()).hexdigest()=='4db1d76ad183fc16bb4f8495fd12b8a98e70da3812c3d3955380220bd9883e94'
cf=P/f'coefficients{tag}.txt'
assert hashlib.sha256(cf.read_bytes()).hexdigest()=={'1':'b704d1ca6030bcbe562cbcd4cbfbb0b8c0ad1ff45ea516332b15f71123a73ed1','05':'bee5b291ff8f33029c0bec3dfe050b49509aa8f2515d958adefe42ee17116a92'}[tag]
c=list(map(int,cf.read_text().split()));D=dict(zip(old,c));B={}
for orb in orbs:
 a=round(F(sum(s*D.get(x,0)for x,s in orb['entries']),orb['orbit']))
 for x,s in orb['entries']:B[x]=a*s
assert set(B)==seen
if state=='truncated':B={x:B[x]for x in old}
REPS=json.loads("[[0,2,3,4,5,6,7,8,9,10,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,49,59,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,316],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,290],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,296],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,267,268,269,270,271,272,273,274,275,276,277,302],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,277,331],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,35,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,322],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,38,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,295]]")
AMPS={'1':[139782948,166014280,157306808,167146835,154133918,-166762523,-170212103,-156517664],'05':[95491228,104062884,100447807,104572281,99114148,-104333398,-105949299,-100185747]}
if state=='projected':
 for rep,A in zip(REPS,AMPS[tag]):
  orb={}
  for p,z in zip(G,ch):
   a,s=act(rep,p);s*=z
   if a in orb:assert orb[a]==s
   orb[a]=s
  assert len(orb)==96 and not set(orb)&set(B)
  for a,s in orb.items():B[a]=A*s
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
assert len(B)=={'projected':12891,'base':12123,'truncated':12001}[state]
basis=old+sorted(set(B)-oldset);assert len(basis)==len(B)
assert all(abs(a)<=10**12 for a in B.values())
def mem(name,data):
 f=os.memfd_create(name);assert os.write(f,data)==len(data);os.lseek(f,0,0);return f
a=mem('basis',('\n'.join(' '.join(map(str,x))for x in basis)+'\n').encode());b=mem('amp',('\n'.join(str(B[x])for x in basis)+'\n').encode())
# Run existing prior exact audited engine (source in prior archive), no write to disk.
assert hashlib.sha256(Path('qmbl_sc_cid38_54/'+method+'.cpp').read_bytes()).hexdigest()=={'cert_sc':'de186cba24eaf9bacb621588742ed0592783e50e4174fd5ded876af1d64153c3','independent_sc':'42124635f44c6e91658f3bc9028f30a7236768a8cf18e05a5dc5ec70085c2950'}[method]
t=time.monotonic()
r=subprocess.run(['qmbl_sc_cid38_54/'+method,'14',f'/proc/self/fd/{a}',f'/proc/self/fd/{b}','54'],pass_fds=(a,b),capture_output=True,text=True);assert r.returncode==0,r.stderr
dim,Z,T=map(int,r.stdout.splitlines()[0].split());assert dim==len(B) and Z==sum(z*z for z in B.values()) and T==sum(z*z*sum(sum(v*v for v in k[i%K])for i in o)for o,z in B.items())
print('elapsed',time.monotonic()-t,'method',method,'tag',tag,'state',state,flush=True)
print(r.stdout,end='')
