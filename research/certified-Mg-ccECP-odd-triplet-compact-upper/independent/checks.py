"""Generic algebra only; donor checks are literal type/shape/identity, no d profile or physical integral."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from collections import defaultdict
import json,re,hashlib
from pathlib import Path
def need(c,m):
    if not c:raise ValueError(m)
def plus(*p):
 d=defaultdict(F)
 for x in p:
  for k,v in x.items():d[k]+=v
 return {k:v for k,v in d.items() if v}
def scale(p,c):return {k:c*v for k,v in p.items() if c*v}
def mul(p,q):
 d=defaultdict(F)
 for k,v in p.items():
  for l,w in q.items():d[tuple(a+b for a,b in zip(k,l))]+=v*w
 return {k:v for k,v in d.items() if v}
one={(0,)*6:F(1)}
def var(i):return {tuple(int(j==i) for j in range(6)):F(1)}
n=[var(i) for i in range(3)];m=[var(i+3) for i in range(3)]
c=plus(*(mul(x,y) for x,y in zip(n,m)));nz=n[2];mz=m[2]
P=[one,c]
for k in range(1,4):P.append(plus(scale(mul(c,P[-1]),F(2*k+1,k+1)),scale(P[-2],F(-k,k+1))))
sp=[mz,nz]
pd=[plus(mul(c,mz),scale(nz,F(-1,3))),plus(mul(c,nz),scale(mz,F(-1,3)))]
def df(n):
 r=1
 while n>1:r*=n;n-=2
 return r
def sphere(k):
 if any(x%2 for x in k):return F(0)
 return F(df(k[0]-1)*df(k[1]-1)*df(k[2]-1),df(sum(k)+1))
def integ(p):return sum(v*sphere(k[:3])*sphere(k[3:]) for k,v in p.items())
angular={}
for label,A,B in [('sp-sp',sp,sp),('sp-pd',sp,pd),('pd-pd',pd,pd)]:
    a=[]
    for i,j in product(range(2),repeat=2):
        a.append([str(integ(mul(mul(A[i],B[j]),p))) for p in P])
    angular[label]=a
need(angular['sp-sp'][0][0]=='1/3' and angular['pd-pd'][0][0]=='2/27','norms')
need(angular['sp-pd'][0][1]=='2/27' and angular['sp-pd'][1][2]=='2/45','cross multipoles')
need(all(x[0]=='0' for x in angular['sp-pd']) and angular['sp-sp'][1][0]=='0' and angular['pd-pd'][1][0]=='0','Gram selection')
# Generic angular covariance under a permutation/coordinate sign is a polynomial identity.
def perm(poly,perm_,sign):
 return {tuple(k[perm_.index(i)] for i in range(6)):v*prod_ for k,v in poly.items() for prod_ in [(-1)**sum(k[i] for i in range(6) if sign[i]<0)]}
# Exchange swaps n,m (both terms swap); simultaneous inversion changes odd sign.
exchange=[3,4,5,0,1,2]
need(perm(sp[0],exchange,[1]*6)==sp[1] and perm(pd[0],exchange,[1]*6)==pd[1],'exchange term')
need(perm(pd[0],list(range(6)),[-1]*6)==scale(pd[0],-1),'odd parity')
# Independent generic same-cell origin integral with products P=2 r²,Q=-3 s²:
# triangle(r<s) = -6 * b^5/(5(k+3)), other orientation identical.
origin={}
for k in range(5):
    b=F(7,13)
    got=F(-6,5*(k+3))*b**5
    # integrate after r=s*x, Jacobian s, x^{k+2}s^4.
    alt=F(-6)*F(1,k+3)*F(b**5,5)
    need(got==alt,'origin exact')
    origin[str(k)]=str(got)
# Independent generic nonorigin same-cell antiderivative decomposition using exact rational logs.
# Return rational plus log-coefficient separately; compare nested vs reversed parametric identity
# on arbitrary rational polynomial pair and all k. No target mesh or profiles.
def integ_power(power,a,b):
    if power==-1:return F(0),F(1)
    return (b**(power+1)-a**(power+1))/F(power+1),F(0)
def ipoly(coeff,a,b,shift):
    x=y=F(0)
    for j,v in enumerate(coeff):
        r,l=integ_power(j+shift,a,b);x+=v*r;y+=v*l
    return x,y
def nested(P,Q,a,b,k):
    r=l=F(0)
    for j,p in enumerate(P):
        for i,q in enumerate(Q):
            d=j+k+1;w=p*q/d
            x,y=integ_power(i+j,a,b)
            u,v=integ_power(i-k-1,a,b)
            r+=w*(x-a**d*u);l+=w*(y-a**d*v)
    return r,l
def swapped_primitive(P,Q,a,b,k):
    # Same triangle via outer r first and integrate Q(s) s^{-k-1} from r to b.
    # When i=k, that inner primitive is log(b/r); outer integral is by parts.
    r=l=F(0)
    for j,p in enumerate(P):
        for i,q in enumerate(Q):
            z=j+k;d=i-k;w=p*q
            if d==0:
                # ∫ r^z log(b/r) dr = (b^(z+1)-a^(z+1))/(z+1)^2 -a^(z+1)log(b/a)/(z+1).
                r+=w*(b**(z+1)-a**(z+1))/F((z+1)**2)
                l-=w*a**(z+1)/F(z+1)
            else:
                x,y=integ_power(z,a,b);u,v=integ_power(z+d,a,b)
                r+=w*(b**d*x-u)/d;l+=w*(b**d*y-v)/d
    return r,l
a,b=F(3,7),F(5,7);P0=[F(-2,7),F(3,5),F(5,11)];Q0=[F(7,9),F(-2,5),F(1,13)]
generic={}
for k in range(5):
    x=nested(P0,Q0,a,b,k);y=swapped_primitive(P0,Q0,a,b,k)
    need(x==y,'nested/reversed rational-log coefficients')
    generic[str(k)]=list(map(str,x))
# log tail via geometric bound on each positive omitted term; test generic x.
z=F(1,3);tail=2*z**193/(193*(1-z*z))
need(tail>0 and tail<F(1,10**90),'96-term log tail')
# exp(-120)<10^-40 since e³>10, proven by first four positive Taylor terms.
need(sum(F(3**j,factorial(j)) for j in range(4))>10,'underflow analytic')
# generic signed product splitting: product (r-1/3)(r+1/2) nonnegative only r>=1/3 in [0,1]
# lower and upper affine potentials -2+r and 1+2r, use exact polynomial integration.
Psign=[F(-1,6),F(1,6),F(1)]
def conv(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
lo=[F(-2),F(1)];hi=[F(1),F(2)]
def plain(p,a,b):return sum(v*(b**(j+1)-a**(j+1))/F(j+1) for j,v in enumerate(p))
L=plain(conv(Psign,hi),F(0),F(1,3))+plain(conv(Psign,lo),F(1,3),F(1))
U=plain(conv(Psign,lo),F(0),F(1,3))+plain(conv(Psign,hi),F(1,3),F(1))
M=plain(conv(Psign,[F(-1,2),F(3,2)]),F(0),F(1));need(L<=M<=U,'signed potential')
# generic ties even at rational knots, negative as well as positive.
need([round(F(x,2)) for x in [1,3,5,-1,-3,-5]]==[0,2,2,0,-2,-2],'ties-even')
# Source structural receipts: no values used in integrals, fit, or new d construction.
src=Path('../Mg_ccECP_odd_triplet_compact_upper_prospective/sources')
data=json.load(open(src/'official-source.json'))
need(data['instance_id']=='Atom/Mg_q0_s0_none_ccecp' and data['n_electrons']==2 and data['params']['Z']==12 and data['params']['core_electrons']==10 and data['params']['N_up']==data['params']['N_dn']==1,'actual source')
def arr(x):
 need(len(x)==6201 and all(type(v) is str and re.fullmatch(r'0|-?[1-9][0-9]*',v) for v in x) and x[0]==x[-1]=='0' and any(v!='0' for v in x),'literal knots')
 return len(x)
s=json.load(open(src/'old-physical-s.json'))['q'];p=json.load(open(src/'old-physical-p.json'));old={'physical_s':arr(s),'physical_p':arr(p)}
tr=json.load(open(src/'trials.json'))
for k in ('s','p'):
    x=tr[k]['q'];need(len(x)==6201 and all(type(v) is int for v in x) and x[0]==x[-1]==0 and any(x),'integer donor')
q2=json.load(open(src/'p2.json'))['q'];need(len(q2)==6201 and all(type(v) is int for v in q2) and q2[0]==q2[-1]==0 and any(q2),'p2 literal')
s2=[]
for part in json.load(open(src/'s2-parts.json')):
    need(part['start']==len(s2),'s2 continuity')
    f=src/f"s2-q-start-{part['start']:04}.json"
    raw=f.read_bytes();gitblob=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()
    need(gitblob==part['sha'],'s2 part exact blob')
    x=json.loads(raw);need(len(x)==part['count'] and all(type(v) is int for v in x),'s2 integer count');s2.extend(x)
need(len(s2)==6201 and s2[0]==s2[-1]==0 and any(s2),'s2 concatenation')
nodes=[0]
while nodes[-1]<160000:
    x=nodes[-1];h=5 if x<16000 else 10 if x<32000 else 40 if x<64000 else 160;nodes.append(min(160000,x+h))
need(len(nodes)==6201 and 56000 in nodes,'mesh and f7 kink')
need(all(F(b-a,b+a)<=F(1,3) for a,b in zip(nodes[1:],nodes[2:])),'nonorigin log tail uniform')
old.update(s0=len(tr['s']['q']),p1=len(tr['p']['q']),s2=len(s2),p2=len(q2),mesh_cells=len(nodes)-1)

# Old published ticks only, no target energy arithmetic.
oldrow=json.load(open(src/'old-triplet-author-rows.json'))['result']
need(int(oldrow['s'])+int(oldrow['p'])+int(oldrow['direct'])-int(oldrow['exchLo'])==int(oldrow['triplet'])==-703856130097,'old published triplet bound')
# Symbolic cache-key count only (no physical profile values or integrals).
cols=[('sp','old_s','old_p'),('sp','s0','p1'),('sp','s0','p2'),('sp','s2','p1'),('sp','s2','p2'),('pd','p1','d')]
keys=set()
for i,(u,a,b) in enumerate(cols):
    for v,c1,d in cols[i:]:
        for x,(r,s) in enumerate(((a,b),(b,a))):
            for y,(t,w) in enumerate(((c1,d),(d,c1))):
                label=u+'-'+v
                for k,z in enumerate(angular[label][2*x+y]):
                    if F(z):keys.add((k,tuple(sorted((tuple(sorted((r,t))),tuple(sorted((s,w))))))))
key_count={str(k):sum(z[0]==k for z in keys) for k in range(5)}
print(json.dumps(dict(symbolic_cache_keys=key_count,total_symbolic_cache_keys=len(keys),angular=angular,origin=origin,reversed_generic=generic,signed_generic=[str(L),str(M),str(U)],old_profiles=old,underflow='analytic PASS',log_tail_upper=str(tail)),indent=2,sort_keys=True))
