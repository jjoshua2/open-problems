import json,sys,math
from itertools import combinations,product
from fractions import Fraction as F
from collections import Counter
import hashlib,zlib,base64,struct
from mpmath import iv
iv.dps=75
w=json.loads(sys.argv[1]);rows=json.loads(sys.argv[2]);compar=json.loads(sys.argv[3])
for t in w:
 raw=zlib.decompress(base64.b64decode(t['armor']));assert hashlib.sha256(raw).hexdigest()==t['sha256']
 q=struct.unpack('<'+'i'*(len(raw)//4),raw)
 p,u=t['p'],t['u'];words=[sum(1<<j for j in x) for x in combinations(range(8),p)]
 # literal spin-major occupancy basis; alternate signed directed hop on 16 modes
 B=[a|(b<<8) for a,b in product(words,repeat=2)];assert len(B)==len(q)
 mp=dict(zip(B,q));norm=sum(x*x for x in q);E=0
 edges=[(x+4*y,x+4*y+1) for y in range(2) for x in range(3)]+[(x,x+4) for x in range(4)]
 for s,c in mp.items():
  E+=u*(p-((s&255)&(s>>8)).bit_count())*c*c
  for a,b in edges:
   for off in [0,8]:
    for i,j in [(a+off,b+off),(b+off,a+off)]:
     if s>>i&1 and not s>>j&1:
      mask=((1<<max(i,j))-1)^((1<<(min(i,j)+1))-1)
      dest=s^(1<<i)^(1<<j)
      E-=c*mp[dest]*(-1)**((s&mask).bit_count())
 assert norm==t['norm'] and E==t['num'],(p,u,E,t['num'])
 print('tile literal 16-mode directed',u,p,norm,E)
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
def endpoint(x,upper):
 s,m,e,b=x._mpi_[int(upper)];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def lo(x):return endpoint(x,0)
def hi(x):return endpoint(x,1)
def rnd(a,b):return [str(F((a*10**12).__floor__(),10**12)),str(F((b*10**12).__ceil__(),10**12))]
# independent algebraic exact spectral degeneracies from eight roots
co=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
cnt=Counter((-a-c,-b-d)for (a,b),(c,d) in product(co,repeat=2))
sp=sorted(cnt,key=lambda ab:ab[0]+math.sqrt(2)*ab[1]);assert sum(cnt.values())==64
for x,y in zip(sp,sp[1:]):assert x[0]+x[1]*iv.sqrt(2)<y[0]+y[1]*iv.sqrt(2)
eps=[v(a)+b*iv.sqrt(2) for a,b in sp for _ in range(cnt[a,b])]
def C(p):return -sum(eps[:p])
from functools import lru_cache
@lru_cache(None)
def atom(p,u,T):
 # direct exp sum, no shift needed arbitrary interval exponent
 terms=[math.comb(64,p)*math.comb(p,m)*math.comb(64-p,p-m)*iv.exp(v(u*m/T)) for m in range(max(0,2*p-64),p+1)]
 return iv.ln(sum(terms))
@lru_cache(None)
def heat(T):return iv.ln(sum(iv.exp(-e/v(T))for e in eps)/64)
L={(25,4):F(-122673,50000),(25,8):F(-922273,250000),(28,4):F(-8253,3125),(28,8):F(-1016023,250000),(32,4):F(-36137,12500),(32,8):F(-1141023,250000)}
out=[]
for r in rows:
 p,u,T=r['p'],r['u'],F(r['T']);rho=F(p,64);U=F(r['Utrial'])
 E={t['p']:F(t['E'])for t in w if t['u']==u}
 assert U==((32-p)*E[3]+(p-24)*E[4]-u*p)/64
 K0=lo(-2*C(p)/64);assert K0>=F(r['K0'])
 e=U+T*hi(2*iv.ln(iv.mpf(math.comb(64,p)))/64)
 bl=max(rho*rho,(K0-e)/u);bh=rho
 if u==8:bl=max(bl,(L[p,4]-e)/4)
 if u==4:bh=min(bh,(e-L[p,8])/4)
 dl,dh=al,ah=rho*rho,rho
 if T>=F(1,2):
  r0=F(p,64-p);xlo={};xhi={}
  for q in [p-1,p]:
   xlo[q]=lo(v(r0)*iv.exp(-(C(p)+u*min(p,q))/v(p*T)))
   xhi[q]=hi(v(r0)*iv.exp((C(p-1)-u*max(0,q-p+1))/v((64-p)*T)))
  l,h=xlo[p],xhi[p];yl=xlo[p-1]*lo(iv.exp(v(F(u,T))));yh=xhi[p-1]*hi(iv.exp(v(F(u,T))))
  fac=lo(1/(iv.exp(v(2/T))+iv.exp(v(-2/T)))**2*4)
  # evaluate extremal corner ratios literally (not formula assumption)
  val=[]
  for x,y in product([l,h],[yl,yh]):
   z=1+2*x+x*y;val.append((fac/z,2*fac*x/z,fac*x*y/z))
  p0,p1,p2=[min(x[i] for x in val) for i in range(3)]
  if p==32:p0=p2=fac/(2+2*h);p1=fac*l/(1+l)
  dl=max(dl,p2,p0-1+2*rho);dh=min(dh,rho-p1/2)
  fhi=hi(-v(T)*atom(p,u,T)/64)
  for de in map(F,['.5','1','2','3','4','6','8','12','16','24','32','48']):
   fl=lo(-v(T)*(atom(p,u-de,T)+2*p*heat(T))/64)
   fh=lo(-v(T)*(atom(p,u+de,T)+2*p*heat(T))/64)
   al=max(al,(fl-fhi)/de);ah=min(ah,(fhi-fh)/de)
 for label,pair in [('base',(bl,bh)),('dephase',(dl,dh)),('atom',(al,ah)),('selected',(max(bl,dl,al),min(bh,dh,ah)))]:
  assert rnd(*pair)==r[label],(r['p'],r['u'],r['T'],label,rnd(*pair),r[label])
 out.append(r)
print('all72 alternate exact outward endpoints match')
cc=[]
for r in out:
 for t in out:
  if (r['u'],r['p'])!=(t['u'],t['p']) or F(r['T'])>=F(t['T']):continue
  a,b=map(F,r['selected']);c,d=map(F,t['selected']);status='decrease'if a>d else 'increase'if c>b else 'overlap'
  cc.append([r['u'],r['p'],r['T'],t['T'],status,str(a-d if status=='decrease'else c-b if status=='increase'else F(0))])
assert cc==compar
print('all396 comparisons exact match',Counter(x[4]for x in cc))
for mode in ['base','dephase','atom','selected']:
 n=sum(sum(a!=b for a,b in zip(r[mode],r['base']))for r in out) if mode=='selected' else sum(sum((F(a)>F(b) if i==0 else F(a)<F(b))for i,(a,b) in enumerate(zip(r[mode],r['base'])))for r in out)
 match=0
 for r in out:
  for t in out:
   if (r['u'],r['p'])!=(t['u'],t['p']) or F(r['T'])>=F(t['T']):continue
   a=max(F(r['base'][0]),F(r[mode][0]));d=min(F(t['base'][1]),F(t[mode][1]))
   match+=a>d
 print(mode,'strict endpoints',n,'decreases with base',match)
