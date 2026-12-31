import os, time, json, math, hashlib, resource
from fractions import Fraction
from pathlib import Path
import numpy as np
start=time.monotonic()
P=Path(__file__).resolve().parent
S=10**12; F=10**9; E=-10605674015784; M=9; K=55
def dump(n,x): (P/n).write_text(json.dumps(x,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ceil(a,b):return -((-a)//b)
def guard(label):
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    now=time.monotonic()-start
    print(label,now,rss,flush=True)
    assert rss<512*1024 and now<110
    return now,rss
words=[u|(d<<8) for u in range(256) if u.bit_count()==4 for d in range(256) if d.bit_count()==4]
idx={x:i for i,x in enumerate(words)}
D=[((w&255)&(w>>8)).bit_count() for w in words]
adj=[]; gs=[]
for i,w in enumerate(words):
    a=[]
    for s in (0,8):
        for j in range(7):
            for u,v in [(s+j,s+j+1),(s+j+1,s+j)]:
                if (w>>v)&1 and not (w>>u)&1:
                    w1=w^(1<<v); w2=w1^(1<<u)
                    assert ((w&((1<<v)-1)).bit_count()+(w1&((1<<u)-1)).bit_count())%2==0
                    a.append(idx[w2])
    assert len(a)==len(set(a)); adj.append(a)
    rho=[((w>>j)&1)+((w>>(8+j))&1)-1 for j in range(8)]
    assert sum(rho)==0 and sum(x*x for x in rho)==2*D[i]
    pair=[sum((rho[j]+sgn*rho[7-j])**2 for j in range(4)) for sgn in (1,-1)]
    assert sum(pair)==4*D[i]
    g=[]
    for x in pair:
        n=F*F*x//8; assert n*8==F*F*x
        q=math.isqrt(n);g.append(q+(q*q<n))
    assert sum(x*x for x in g)<=500001000000000000*D[i] and (D[i]>0 or g==[0,0])
    gs.append(g)
assert len(words)==4900 and sum(map(len,adj))==39200
assert all(i in adj[j] for i,a in enumerate(adj) for j in a)
knots={}
for u,floor in zip((0,2,4,5,6,7,8),(-9517540966288,-6225634144683,-4235806999379,-3593490652487,-3103863038099,-2723099919327,-2420831432203)):
    q=[int(x) for x in json.loads((P/f'knot{u}.json').read_text())['q']]
    assert len(q)==4900 and min(q)>0
    lo=min((u*D[i]*q[i]-sum(q[j] for j in adj[i]))*S//q[i] for i in range(4900)); assert lo==floor,(u,lo,floor)
    knots[u]=lo
def lam(u):
    if u<=0:return knots[0]+4*u
    for a,b in zip(list(knots)[:-1],list(knots)[1:]):
        if u<=b*S:
            return (knots[a]*(b*S-u)+knots[b]*(u-a*S))//((b-a)*S)
    return knots[8]
def v(z):return 8*S-ceil(z*500001000000,S)
# Uniform rational analytic barrier; fixed d_r for all r >=100.
theta=Fraction(500001,1000000)
sl=Fraction(knots[6]-knots[5],S)
eps=-Fraction(E,S)-8+Fraction(knots[6],S)+Fraction(1,2)+(2-4*theta)*sl
Aconst=theta*sl
assert 0<sl<Fraction(1,2) and eps>Fraction(1808977685,10**12)
assert Fraction(101,20)>Fraction(1,2)+Fraction(4,102)
assert 5*(2+Fraction(16,102))<11
assert Aconst<Fraction(251,1000) and 4-11*Fraction(251,1000)==Fraction(1239,1000)
d100=Fraction(100,4)-Fraction(1,2)-Fraction(4,101)
d=d100.numerator*S//d100.denominator; tails=[]
dump('analytic.json',dict(epsilon=str(eps),A=str(Aconst),d100_exact=str(d100),d100_floor=d,slack='epsilon+1.239/(r+1)>0 for all r>=100'))

for r in range(99,M,-1):
    z=ceil((r+1)*S*S,d); u=v(z); d=r*S//4-E-8*S+lam(u)
    tails.append([r,z,u,d]); assert d>0
z=ceil((M+1)*S*S,d)
dump('tail.json',dict(knots=knots,rational_barrier='d_r=r/4−1/2−4/(r+1)',pivots=tails,z9=z))
ct=[(p,r) for p in range(M+1) for r in range(M+1-p)]; ci={x:i for i,x in enumerate(ct)}
assert len(ct)==K

old=P.parent/'hh_reflection_rational_author'
assert sha(old/'SHA256SUMS')=='2964a16f507fb2e28b77d59e5562849800d49537179702ffc6abc382a2b28a2c'
assert sha(old/'rows.txt')=='038bbd715213e461b5434001a53c78daba7038ea0232325bcc935237269e7b0a'
for line in (old/'SHA256SUMS').read_text().splitlines():
 h,f=line.split(maxsplit=1);assert sha(old/f)==h
assert (P/'tail.json').read_bytes()==(old/'tail.json').read_bytes()
assert (P/'analytic.json').read_bytes()==(old/'analytic.json').read_bytes()
q=[int(x) for x in np.fromfile(old/'q.bin',dtype='<i8')]
r0=[int(x) for x in (old/'rows.txt').read_text().splitlines()]
J=[45,46,49,269490,269491,269494];assert [j for j,x in enumerate(r0) if x<=0]==J
Jset=set(J);n=4900*K;assert len(q)==len(r0)==n and min(q)>0
def row(i,k):
 p,r=ct[k]; rank=p+r;x=i*K+k;base=i*K
 diag=(8*D[i]*S+rank*S//4-E-8*S)*S-(z*500001000000*D[i] if rank==M else 0)
 b={x:diag}
 for j in adj[i]:b[j*K+k]=-S*S
 for g,c in enumerate((p,r)):
  up=(p+1,r) if g==0 else (p,r+1)
  dn=(p-1,r) if g==0 else (p,r-1)
  if up in ci:b[base+ci[up]]=-(S*S//F)*gs[i][g]
  if c:b[base+ci[dn]]=-(S*S//F)*gs[i][g]*c
 return {j:v for j,v in b.items() if v}
# Entire literal old bank and affected incoming edges independently recomputed.
jj=[]; outside={}; old_min=None
for x in range(n):
 i,k=divmod(x,K);b=row(i,k)
 v=sum(c*q[j] for j,c in b.items());assert v==r0[x]
 if x in Jset:
  jj.append([b.get(j,0) for j in J])
  assert b[x]>=36*S*S
  assert sum(b.get(j,0) for j in J)>=32*S*S and sum(abs(b.get(j,0)) for j in J if j!=x)<2*S*S
 else:
  incoming=[(j,b[j]) for j in J if j in b]
  if incoming:
   assert len(incoming)==1 and abs(incoming[0][1])<3*S*S and r0[x]>1171*S*S
   outside[x]=incoming
  else:assert r0[x]>0
assert len(outside)==16 and min(r0[j] for j in J)>-228*S*S
assert [(i,j) for i in range(6) for j in range(6) if i!=j and jj[i][j]]==[(0,1),(1,0),(3,4),(4,3)]
guard('old check')
rhs=[-r0[j]+100*S*S for j in J]; delta=[None]*6
for i,j in [(0,1),(3,4)]:
 a,b,c,d=jj[i][i],jj[i][j],jj[j][i],jj[j][j];det=a*d-b*c;assert det>0
 delta[i]=Fraction(rhs[i]*d-b*rhs[j],det);delta[j]=Fraction(a*rhs[j]-c*rhs[i],det)
for i in (2,5):delta[i]=Fraction(rhs[i],jj[i][i])
assert all(0<d<=Fraction(41,4) for d in delta)
assert all(sum(Fraction(jj[i][j])*delta[j] for j in range(6))==rhs[i] for i in range(6))
inc=[ceil(d.numerator,d.denominator) for d in delta];assert all(1<=k<=11<=16 for k in inc)
q1=q.copy()
for j,k in zip(J,inc):q1[j]+=k
np.array(q1,dtype='<i8').tofile(P/'q.bin')
(P/'QFREEZE.sha256').write_text(sha(P/'q.bin')+'  q.bin\n')
dump('correction.json',dict(J=J,restricted=jj,rhs=rhs,delta=list(map(str,delta)),increment=inc,outside=outside,old_q=[q[j] for j in J],new_q=[q1[j] for j in J]))
rows=[]; changed=[];bad=[];mn=None;at=-1
for x in range(n):
 i,k=divmod(x,K);b=row(i,k);v=sum(c*q1[j] for j,c in b.items());rows.append(str(v))
 if v!=r0[x]:changed.append(x)
 if v<=0:bad.append(x)
 if x in Jset:assert v>98*S*S
 if x in outside: assert v>r0[x]-48*S*S
 if x not in Jset and x not in outside: assert v==r0[x]
 if mn is None or v<mn:mn=v;at=x
(P/'rows.txt').write_text('\n'.join(rows)+'\n')
elapsed,rss=guard('proof complete')
dump('result.json',dict(status='PASS' if not bad else 'NONWIN',target_ticks=E,n=n,bad=bad,min_row=str(mn),at=at,changed=changed,elapsed=elapsed,rss=rss))
