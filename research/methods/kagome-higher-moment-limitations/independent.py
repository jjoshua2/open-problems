# Independent bit-symplectic Pauli implementation; no author kernel.
from itertools import product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import factorial,isqrt
def word(i,t):return (1<<i if t in (1,2) else 0,1<<i if t in(2,3) else 0)
def mul(p,q):
 x,z=p;y,w=q;a,b=x^y,z^w
 ph=((x&z).bit_count()+(y&w).bit_count()+2*(z&y).bit_count()-(a&b).bit_count())%4
 return (a,b),ph
def comm(p,q):
 w,ph=mul(p,q)
 if ph%2:return w,2 if ph==1 else -2 # i factor represented separately
 return None
def pair(i,j,a,b):return (word(i,a)[0]|word(j,b)[0],word(i,a)[1]|word(j,b)[1])
def mom(E,N,col):
 C=[2 if c%3==0 else -1 for c in col];R=[(0,1,-1)[c%3]for c in col]
 dx=[(C[i]-C[j],R[i]-R[j])for i,j in E]
 h={pair(i,j,t,t):1 for i,j in E for t in (1,2,3)}
 cur=[[(pair(i,j,2,1),1),(pair(i,j,1,2),-1)]for i,j in E]
 inc=[[]for _ in range(N)]
 for k,(i,j)in enumerate(E):inc[i].append(k);inc[j].append(k)
 def bits(p):
  m=p[0]|p[1];out=[]
  while m:
   b=m&-m;out.append(b.bit_length()-1);m-=b
  return out
 out=defaultdict(int)
 for j,((u,v),Cj) in enumerate(zip(E,cur)):
  for b in set(inc[u]+inc[v]):
   for t in [1,2,3]:
    p=pair(*E[b],t,t)
    for q,sg in Cj:
     z=comm(p,q)
     if z is None:continue
     r,c=z
     for k in set(k for i in bits(r)for k in inc[i]):
      dg=dx[k][0]*dx[j][0]+3*dx[k][1]*dx[j][1]
      if not dg:continue
      for a,se in cur[k]:
       rr=comm(a,r)
       if rr is not None:out[rr[0]]-=rr[1]*c*sg*se*dg
 return h,{p:c for p,c in out.items()if c}
def addmul(H,P):
 real=defaultdict(int);imag=defaultdict(int)
 for p,c in H.items():
  for q,d in P.items():
   w,k=mul(p,q)
   if k%2:imag[w]+=c*d*(1 if k==1 else -1)
   else:real[w]+=c*d*(1 if k==0 else -1)
 assert not any(imag.values()),len(imag)
 return {p:c for p,c in real.items()if c}
def dot(a,b):return sum(c*b.get(p,0)for p,c in a.items())
def trprod(p,A,B):
 r=i=0
 for q,c in A.items():
  w,k=mul(p,q);v=c*B.get(w,0)
  if k%2:i+=v*(1 if k==1 else -1)
  else:r+=v*(1 if k==0 else -1)
 assert i==0
 return r
# Generate physical kagome coordinates, edges by nearest-neighbor vectors, not cell edge list.
L=6;pts=[(2*x+(s==1),2*y+(s==2))for x,y,s in product(range(L),range(L),range(3))]
N=len(pts);idx={p:i for i,p in enumerate(pts)}
E=set()
for i,(x,y)in enumerate(pts):
 for a,b in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]:
  q=((x+a)%(2*L),(y+b)%(2*L))
  if q in idx:E.add(tuple(sorted((i,idx[q]))))
E=sorted(E);assert len(E)==216 and all(sum(i in e for e in E)==4 for i in range(N))
colorG=[];colorK=[]
for x,y in pts:
 s=1 if x%2 else (2 if y%2 else 0);c=(0,2,1)[s];colorG.append(c);colorK.append((x//2-y//2+c)%3)
assert all(a[i]!=a[j]for i,j in E for a in [colorG,colorK])
# Literal oriented chordless six-cycles, count paths then divide12.
adj=[{b if a==i else a for a,b in E if i in (a,b)}for i in range(N)]
cycles=[]
def extend(path):
 if len(path)==6:
  if path[0] not in adj[path[-1]]:return
  if any(path[j] in adj[path[i]] for i in range(6)for j in range(i+2,6)if (i,j)!=(0,5)):return
  cycles.append(path);return
 for j in adj[path[-1]]:
  if j not in path:extend(path+[j])
for i in range(N):extend([i])
assert len(cycles)==36*12
assert all(len({colorG[i]for i in p})==3 and [colorG[i]for i in p[:3]]==[colorG[i]for i in p[3:]] and len({colorK[i]for i in p})==2 and all(colorK[p[i]]==colorK[p[i%2]]for i in range(6))for p in cycles)
print("independent elementary hexagons",len(cycles)//12,flush=True)
H,A=mom(E,N,colorG);H2,B=mom(E,N,colorK);assert H==H2
den=256*N
D={p:A.get(p,0)-B.get(p,0)for p in set(A)|set(B)};D={p:c for p,c in D.items()if c}
assert F(sum(abs(c)for c in A.values()),den)==F(sum(abs(c)for c in B.values()),den)==F(129,2)
assert len(D)==10368 and F(sum(abs(c)for c in D.values()),den)==27
print("D support",Counter((x|z).bit_count()for x,z in D),"caps",F(sum(abs(c)for c in A.values()),den),F(sum(abs(c)for c in D.values()),den),flush=True)
H2=addmul(H,H)
print("H2 nonzero",len(H2),"D2",F(sum(c*c for c in D.values()),den**2),"H4",F(sum(c*c for c in H2.values()),256),flush=True)
# Convert each graph symmetry to site permutation; exact graph automorphism.
maps=[]
for fn in [lambda x,y:(x+2,y),lambda x,y:(x,y+2),lambda x,y:(-x-y+1,x),lambda x,y:(-x,-y),lambda x,y:(y,x)]:
 p=[idx[tuple(v%(2*L)for v in fn(x,y))]for x,y in pts];assert sorted(tuple(sorted((p[i],p[j])))for i,j in E)==E;maps.append(p)
def perm(w,p):
 out=0
 while w:
  b=w&-w;out|=1<<p[b.bit_length()-1];w-=b
 return out
def orbs(D):
 left=set(D);rows=[]
 while left:
  w=next(iter(left));orbit={w};todo=[w]
  while todo:
   x,z=todo.pop()
   for p in maps:
    u=perm(x,p),perm(z,p)
    if u not in orbit:orbit.add(u);todo.append(u)
  c=sum(D.get(w,0)for w in orbit);left-=orbit;rows.append((w,c,len(orbit)))
 return rows
def trace(D,den):
 o=orbs(D)
 vals=[F(D.get((0,0),0),den),F(dot(D,H),4*den),F(dot(D,H2),16*den),
 F(sum(c*trprod(w,H,H2)for w,c,n in o if c),64*den),
 F(sum(c*trprod(w,H2,H2)for w,c,n in o if c),256*den)]
 print("orbits",len(o),sum(c!=0 for w,c,n in o),"trace",list(map(str,vals)),flush=True)
 return vals
assert trace(D,den)==[0,0,0,0,F(9,16)]
# equal-time difference independent color dot, 1/2N times phase overlap difference.
# phase overlap is 1 for equal color, -1/2 for different.
Ds={pair(i,j,3,3):3*((colorG[i]==colorG[j])-(colorK[i]==colorK[j]))for i in range(N)for j in range(i+1,N)}
Ds={p:c for p,c in Ds.items()if c}
assert len(Ds)==2592 and F(sum(abs(c)for c in Ds.values()),4*N)==18
assert trace(Ds,4*N)==[0]*5
# normalized trace and high-temperature margin, explicit exact index.
assert F(sum(c*c for c in D.values()),den**2)==F(89,768)
assert F(sum(c*c for c in H2.values()),256)==F(77355,16)
Bnorm=F(162);beta=F(1,200000000);C=2*24*Bnorm**3/120
assert C*beta<F(3,256);Dlo=F(3,512)*beta**4;M5=324**2*F(129,2);nu2=2*M5/Dlo
q=nu2*beta**2/36;l=isqrt(q.numerator//q.denominator)
while l*l<q:l+=1
print("beta remainder margin",str(F(3,256)-C*beta),"nu2",str(nu2),"index",l,flush=True)
# off-list isolated six-ring: Pauli exact 41-power trace, independent from author dense action.
E=[(0,1),(1,2),(2,3),(3,4),(4,5),(0,5)]
H,A=mom(E,6,list(range(6)));_,B=mom(E,6,[i%2 for i in range(6)])
D={p:A.get(p,0)-B.get(p,0)for p in set(A)|set(B)};D={p:c for p,c in D.items()if c};den=256*6
Q={(0,0):1};c=[];z=[]
for k in range(41):
 c.append(F(dot(D,Q),den*4**k));z.append(F(Q.get((0,0),0),4**k))
 if k<40:Q=addmul(Q,H)
frozen=__import__("json").loads("{\n  \"N\": 6,\n  \"bound\": \"39/8\",\n  \"trace_coefficients\": [\n    \"0\",\n    \"9/32\",\n    \"3/16\",\n    \"69/256\",\n    \"141/128\",\n    \"-1449/1024\",\n    \"4143/512\",\n    \"-79557/4096\",\n    \"132063/2048\",\n    \"-2877921/16384\",\n    \"4255179/8192\",\n    \"-95335509/65536\",\n    \"136310595/32768\",\n    \"-3067973937/262144\",\n    \"4336799391/131072\",\n    \"-97566467301/1048576\",\n    \"137299731831/524288\",\n    \"-3085482254049/4194304\",\n    \"4333322970243/2097152\",\n    \"-97296550323477/16777216\",\n    \"136510354262043/8388608\",\n    \"-3063353888929521/67108864\",\n    \"4295749891906359/33554432\",\n    \"-96365675971153509/268435456\",\n    \"135095348979370095/134217728\",\n    \"-3029959116203722977/1073741824\",\n    \"4247033296652500731/536870912\",\n    \"-95242693536901247061/4294967296\",\n    \"133487789062894496691/2147483648\",\n    \"-2993357496957967938609/17179869184\",\n    \"4195138484607070391823/8589934592\",\n    \"-94069050347609630081637/68719476736\",\n    \"131832308860422510031143/34359738368\",\n    \"-2956057155293595463184481/274877906944\",\n    \"4142673744902875880304819/137438953472\",\n    \"-92889425574237419163952149/1099511627776\",\n    \"130175746682350176807637515/549755813888\",\n    \"-2918855022668142381155265777/4398046511104\",\n    \"4090477248820290108549011751/2199023255552\",\n    \"-91718017489649205053084613861/17592186044416\",\n    \"128533039566781165217023533471/8796093022208\"\n  ],\n  \"Z_trace_coefficients\": [\n    \"1\",\n    \"0\",\n    \"9/8\",\n    \"-9/16\",\n    \"99/32\",\n    \"-135/32\",\n    \"891/64\",\n    \"-3717/128\",\n    \"42309/512\",\n    \"-104535/512\",\n    \"71829/128\",\n    \"-3038607/2048\",\n    \"33359247/8192\",\n    \"-90804285/8192\",\n    \"501314157/16384\",\n    \"-2766813417/32768\",\n    \"30718347849/131072\",\n    \"-85363197435/131072\",\n    \"237849206733/131072\",\n    \"-2653781451867/524288\",\n    \"29648965623219/2097152\",\n    \"-82873724547825/2097152\",\n    \"463620944618127/4194304\",\n    \"-2594832548681637/8388608\",\n    \"29057320747255437/33554432\",\n    \"-81369321765283935/33554432\",\n    \"113954393543755563/16777216\",\n    \"-2553822368133777927/134217728\",\n    \"28620300694628511639/536870912\",\n    \"-80193220191883765125/536870912\",\n    \"449429675422207299921/1073741824\",\n    \"-2518887473164343888577/2147483648\",\n    \"28236004382368767405969/8589934592\",\n    \"-79131764945712769448355/8589934592\",\n    \"221772872991159281639151/8589934592\",\n    \"-2486185287553424053553427/34359738368\",\n    \"27871750514163350347979067/137438953472\",\n    \"-78115874465941138955871225/137438953472\",\n    \"437872421419776890047906227/274877906944\",\n    \"-2454473445416621557828391997/549755813888\",\n    \"27516990365836636228108323669/2199023255552\"\n  ],\n  \"results\": [\n    {\n      \"beta\": \"1/4\",\n      \"L\": \"-20540926325666177590896190207299457573514774384994980565919497094345985286248727067085/327954302766056250578802936458431665748933500959140734877385051053584565981086340276488\",\n      \"U\": \"-20540926325666177590896190207299457573514771583426427846406866561304819034459704337731/327954302766056250578802936458431665748933501533821463640362000906516087263504601349176\",\n      \"sign\": \"three<alternating\"\n    },\n    {\n      \"beta\": \"1/2\",\n      \"L\": \"-17161989625960801395272313538877834776114595111383892884154455030565400361/167066025755488387555062946107660800955664932255943267705878340224603723192\",\n      \"U\": \"-17161989625960801395272313538875033207561875598753359842988203241542671007/167066025755488387555062946107661375636393695232893120637399622642864795880\",\n      \"sign\": \"three<alternating\"\n    },\n    {\n      \"beta\": \"1\",\n      \"L\": \"-10289981206907257059127773994717295414999833906198120204926719/120853996195588334159829925239924074701972649113140415750946064\",\n      \"U\": \"-10289981206907257056326205441997782784466792739946331182197365/120853996195588334160404605968687051651825580634422834012018752\",\n      \"sign\": \"three<alternating\"\n    }\n  ]\n}")
assert list(map(str,c))==frozen["trace_coefficients"] and list(map(str,z))==frozen["Z_trace_coefficients"]
# Independent Pauli action to obtain literal matrix row-sum norm.
rows=defaultdict(int)
for (x,zmask),w in D.items():
 ny=(x&zmask).bit_count();assert ny%2==0
 for s in range(64):
  rows[(s^x,s)]+=w*(-1)**(ny//2+(s&zmask).bit_count())
rownorm=F(max(sum(abs(rows[(i,j)])for j in range(64))for i in range(64)),den)
assert rownorm==F(39,8)
print("ring all41 traces exact MATCH; word cap",F(sum(abs(a)for a in D.values()),den),"row cap",rownorm,flush=True)
for beta in [F(1,4),F(1,2),F(1)]:
 n=sum(x*(-beta)**k/factorial(k)for k,x in enumerate(c));d=sum(x*(-beta)**k/factorial(k)for k,x in enumerate(z))
 rem=3**5*(beta*F(9,2))**41/factorial(41)
 norm=rownorm
 assert d-rem>0 and n+norm*rem<0
 low=(n-norm*rem)/(d-rem);high=(n+norm*rem)/(d+rem)
 r=next(t for t in frozen["results"]if F(t["beta"])==beta);assert low==F(r["L"]) and high==F(r["U"])
 print("off-list",beta,float(low),float(high),"exact MATCH",flush=True)
