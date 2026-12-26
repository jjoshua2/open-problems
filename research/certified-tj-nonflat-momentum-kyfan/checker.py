
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
import json
def masks(N,h):
 if N==26:E={(i,(i+d)%26) for i in range(26)for d in (1,5)}
 else:E={(4*y+x,4*(y+dy)+x+dx)for y in range(4)for x in range(4)for dx,dy in ((1,0),(0,1))if x+dx<4 and y+dy<4}
 E={frozenset(e)for e in E};M=len(E);adj=[set().union(*(e-{i}for e in E if i in e))for i in range(N)]
 vals=defaultdict(lambda:defaultdict(list))
 for H in map(set,combinations(range(N),h)):
  A=sum(e<=H for e in E);F4=O4=0;direct4=0
  # exact geometric weight for all eligible creation bonds from input hole mask H
  R=sum(sum(not ((H-e)&f)for f in E)for e in E if e<=H)
  for i,a in enumerate(adj):
   b=len(a&H);d=len(a)-b
   if i in H:F4+=2*b*d;O4+=2*b*d
   elif d:
    F4+=(1+2*b)*(d+1);O4+=2*b*(d+1)
    direct4+=(A+1+2*b)*(d+1)
  if h==4:assert R==44*A+sum((H-e)in E for e in E if e<=H)
  else:assert R==M*A
  for k in (1,2,4,8):
   old=A+F(k,M)*(F(F4,4)-A)
   off=A+F(k,M)*(F(O4,4)-A)
   cre=(F(R,M) if k==1 else F(A))+F(k,M)*(F(F4,4)-A)
   offcre=(F(R,M)if k==1 else F(A))+F(k,M)*(F(O4,4)-A)
   ann=F(k*direct4,4*M)
   # subtract diagonal S total from annihilation expression:
   ann_off=F(k*(direct4-sum((len(a-H)+1)for i,a in enumerate(adj)if i not in H and (a-H))),4*M)
   for name,v in zip(('old','off','create','create_off','ann','ann_off'),(old,off,cre,offcre,ann,ann_off)):
    vals[k][name].append((A,v))
 return M,{k:{n:{a:max(v for b,v in rows if b==a)for a in set(b for b,v in rows)}for n,rows in v.items()}for k,v in vals.items()}
def dual(vals,A,C):
 eq=[(F(1),F(0),F(0)),(F(0),F(1),F(0))]
 for a,b in combinations(vals,2):eq.append((F(b-a),F(int(b>=3)-int(a>=3)),vals[b]-vals[a]))
 best=None
 for (a,b,c),(d,e,f) in combinations(eq,2):
  det=a*e-b*d
  if det==0:continue
  l=(c*e-b*f)/det;m=(a*f-c*d)/det
  if l<0 or m<0:continue
  v=max(z-l*i-m*int(i>=3)for i,z in vals.items())+l*A+m*C
  if best is None or v<best:best=v
 assert best is not None
 return best



# Alternative primal vertices (at most 3 nonzero support points, at most 2 active moment inequalities).
def primal(vals,A,C):
 import itertools
 akeys=sorted(vals);cand=[]
 def feasible(v):
  return all(z>=0 for z in v.values()) and sum(v.values())==1 and sum(i*z for i,z in v.items())<=A and sum(int(i>=3)*z for i,z in v.items())<=C
 def add(v):
  if feasible(v):cand.append(sum(vals[i]*z for i,z in v.items()))
 for i in akeys:add({i:F(1)})
 for i,j in combinations(akeys,2):
  for xi,xj,b in [(i,j,A),(int(i>=3),int(j>=3),C)]:
   if xi==xj:continue
   z=(F(xj)-b)/F(xj-xi);add({i:z,j:1-z})
 for i,j,k in combinations(akeys,3):
  xi,xj,xk=map(lambda x:F(int(x>=3)),(i,j,k));det=F(j-i)*(xk-xi)-F(k-i)*(xj-xi)
  if not det:continue
  y=((A-i)*(xk-xi)-F(k-i)*(C-xi))/det;z=(F(j-i)*(C-xi)-(A-i)*(xj-xi))/det
  add({i:1-y-z,j:y,k:z})
 assert cand
 return max(cand)
from pathlib import Path
# Literal quotient edges, exact space-group permutation.
E=[tuple(sorted((r,(r+d)%26)))for d in (1,5)for r in range(26)]
assert len(E)==len(set(E))==52
rot=lambda r:(-5*r)%26
shift=lambda r:(r+1)%26
def perm(f):return [E.index(tuple(sorted((f(a),f(b)))))for a,b in E]
Tperm=perm(shift);Rperm=perm(rot)
assert sorted(Tperm)==sorted(Rperm)==list(range(52))
assert set(Tperm[:26])==set(range(26)) and set(Rperm[:26])==set(range(26,52))
reachable={0}
for _ in range(52):reachable|={Tperm[i]for i in reachable}|{Rperm[i]for i in reachable}
assert len(reachable)==52
orbits=[];todo=set(range(26))
while todo:
 k=min(todo);O={(pow(-5,i,26)*k)%26 for i in range(4)};todo-=O;orbits.append(sorted(O))
assert sorted(map(len,orbits))==[1,1,4,4,4,4,4,4]
assert [o for o in orbits if len(o)==1]==[[0],[13]]
# real character k=0,13 block: signed tail coefficient for every edge under rotation.
for k,expected in [(0,[[0,1],[1,0]]),(13,[[0,1],[-1,0]])]:
 for d in range(2):
  v=[0]*52
  for r in range(26):v[Rperm[d*26+r]]=(-1)**(r if k==13 else 0)
  for e in range(2):
   for r in range(26):assert v[e*26+r]==expected[e][d]*(-1)**(r if k==13 else 0)
# All six actual metadata sources and exact periods verified separately.
import gzip,base64,hashlib
z=base64.b64decode(Path('prior_results.log').read_text().split('RESULTGZIP ')[1].strip().split(' ')[1]);assert hashlib.sha256(z).hexdigest()=="1a6f0dc002a31d0d4f6b95a3d7e84a3360997a2319b8d50b7329c7e44142d221"
old=json.loads(gzip.decompress(z))['rows'];old={(r['instance'],r['T']):r for r in old}
models={(26,h):masks(26,h)for h in (2,4)}
out=[]
for r in json.loads(Path('prior_inputs.json').read_text()):
 if 'square_26_'not in r['instance']:continue
 h=int(r['instance'].split('_')[3][1:]);M,vv=models[26,h];A=F(r['A']);C=F(r['C']);t=r.get('T','0')
 caps={};off={}
 for k in (1,2,4,8):
  v=vv[k];vals={n:dual(v[n],A,C)for n in ('old','off','create','create_off','ann','ann_off')}
  assert all(primal(v[n],A,C)==vals[n]for n in vals)
  caps[k]=min(vals[n]for n in ('old','create','ann'))
  off[k]=min(vals[n]for n in ('off','create_off','ann_off'))
  if k!=8:
   p=next(x for x in old[r['instance'],t]['rows']if x['k']==k);assert caps[k]==F(p['upper'])and off[k]==F(p['offdiag_upper'])
 # C4 orbit four: equivalent eigenvectors across four distinct Q; two eigenmodes per Q.
 gen=min(caps[1],caps[4]/4)
 gen_sum=min(caps[2],caps[8]/4,2*gen)
 special_sum=min(caps[2],2*caps[1])
 g_off=min(off[1],off[4]/4)
 go_sum=min(off[2],off[8]/4,2*g_off)
 out.append(dict(instance=r['instance'],T=t,A=str(A),C=str(C),kyfan={str(k):str(v)for k,v in caps.items()},offdiag_kyfan={str(k):str(v)for k,v in off.items()},any_mode=str(caps[1]),generic_mode=str(gen),generic_sum=str(gen_sum),special_sum=str(special_sum),generic_offdiag=str(g_off),generic_offdiag_sum=str(go_sum),strict_generic=gen<caps[1],strict_sum=gen_sum<special_sum,strict_off=g_off<off[1],pi_mode=str(min(caps[1],caps[2]/2)),pi_offdiag=str(min(off[1],off[2]/2)),pi_strict=caps[2]/2<caps[1],only_Q0_above=str(max(gen,min(caps[1],caps[2]/2)))))
print('SUMMARY',len(out),sum(r['strict_generic']for r in out),sum(r['strict_sum']for r in out),sum(r['strict_off']for r in out))
assert out==json.loads(Path('rows.json').read_text())
print('all exact primal/dual and 132 momentum envelopes PASS')
