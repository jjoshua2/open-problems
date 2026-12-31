from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import hashlib,json,math,subprocess
import numpy as np
P=Path('../Hubbard-PA256-t12-chord-author')
def gitsha(f):
 b=f.read_bytes();return hashlib.sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()
pins={
 'source.json':'07bb48778178f2e98e6655c3d8d95fc8163dd750',
 'n7_U8_tm03.npz':'420e5dc07e392ed6cca5f04ff075c44f2a036b47',
 'n9_U8_tm02.npz':'588e6d3b31c6908addf944ef4902cef50cfd6e32',
 'n7_U8_tm03.json':'a4ee46e32324346f4b3dcbd2798f11acb5aae225',
 'n9_U8_tm02.json':'c3d0f292d78a4094e00fd51f85da68a562bc0503',
 'archive-breaker-checked.txt':'86dbd8bdf336cd82f227e82c10f7359a3fb0bc48',
 'archive-proof.py':'e20ccc37d4a5d2aadb1fdd253791c5c03126efc6',
 'archive-floors.py':'2cb984fe47f88242856a7d9cbc984f51926c1eda',
 'archive-shapes.py':'505a5c0a971a5fa8f5188e22cedaa73affd90381',
 'archive-cellproof.py':'c10bf1772164537bbf37121be810e88fce718e45'}
assert all(gitsha(P/k)==v for k,v in pins.items())
s=json.loads((P/'source.json').read_text())
assert (s['instance_id'],s['model'],s['n_sites'],s['boundary'],s['params'])==('Hubbard/square_256_PA_107_8_t12','Hubbard',256,'PA',dict(Nf=107,U=8,t1=1,t2=-.25))
assert '- t2 sum_' in s['corrections'][0]['conversion']
assert 'Git mismatch archive-shapes.py' in (P/'failed-pin-time.log').read_text()
assert pins['archive-shapes.py'] in (P/'CORRECTION.txt').read_text()
def around(v):return (Q(math.nextafter(v,-math.inf)),Q(math.nextafter(v,math.inf)))
def donor(name,box,t):
 j=json.loads((P/(name+'.json')).read_text())
 with np.load(P/(name+'.npz'),allow_pickle=False) as a:
  q=json.loads(str(a['q'])); r=a['rows']; z=a['z']; l=a['lam'];sc=a['scale']
  assert not q.get('side') and not q.get('numbers') and q['U']==j['U']==8 and q['tp']==j['tp']==t and q['density']==j['density']==.875
  assert isinstance(r.dtype,np.dtype) and r.dtype.kind in 'iu' and r.ndim==1 and int(r[0])==0 and np.all(r[:-1]<r[1:]) and len(r)==len(l)
  assert all(np.isfinite(x).all() for x in (z,l,sc)) and np.all(sc>0)
  assert (z.ndim,l.ndim,sc.ndim)==(1,1,1) and l[0]==j['mu'] and j['box']==box
  assert j['lost']['16x16A']>=0
  assert name+' value ' in (P/'archive-breaker-checked.txt').read_text()
  metadata=dict(q=q,rows=len(r),z=len(z),lam=len(l),scale=len(sc))
 dv=Q(107,128)-Q(7,8)
 v=around(j['value'])[0]; ml,mh=around(j['mu']); loss=around(j['lost']['16x16A'])[1]
 floor=v+min(ml*dv,mh*dv)-loss-Q(1,10**13)*max(abs(ml),abs(mh))-Q(2,10**12)
 return Q(t),floor,metadata
a,lA,ma=donor('n7_U8_tm03',7,-.3); b,lB,mb=donor('n9_U8_tm02',9,-.2)
t=Q(-1,4); w=(b-t)/(b-a); assert 0<w<1 and w*a+(1-w)*b==t
l=w*lA+(1-w)*lB; ticks=(l*10**6).__floor__(); L=Q(ticks,10**6)
# Direct independent all unordered pairs graph, signs fixed by raw vs minimal oriented dy
edges={}
for i in range(256):
 x,y=divmod(i,16)
 for j in range(i+1,256):
  u,v=divmod(j,16); rawx=u-x; rawy=v-y
  dx=(rawx+8)%16-8;dy=(rawy+8)%16-8
  k=abs(dx)+abs(dy)
  if max(abs(dx),abs(dy))!=1:continue
  assert k in (1,2)
  sign=-1 if rawy!=dy else 1
  edges[i,j]=(k,sign,dx,dy)
  # For any integer momentum indices, phase correction = 2jx*16w_x +(2jy+1)*16w_y mod 32.
  assert (rawx-dx)%16==0 and (rawy-dy)%16==0
  for ix,iy in product(range(16),repeat=2):
   diff=(2*ix*(rawx-dx)+(2*iy+1)*(rawy-dy))%32
   assert diff==(16 if sign<0 else 0)
   assert (-diff)%32==diff # reverse orientation same sign
counts={str((k,s)):sum(v[:2]==(k,s) for v in edges.values()) for k,s in product((1,2),(-1,1))}
assert counts=={'(1, -1)':16,'(1, 1)':496,'(2, -1)':32,'(2, 1)':480}
for i in range(256):
 for k in (1,2): assert sum(i in ij and v[0]==k for ij,v in edges.items())==4
# Independent coordinate generator
other={}
for x,y in product(range(16),repeat=2):
 i=16*x+y
 for dx,dy in ((1,0),(0,1),(1,1),(1,-1)):
  j=16*((x+dx)%16)+(y+dy)%16
  key=tuple(sorted((i,j)));assert key not in other
  other[key]=(abs(dx)+abs(dy),-1 if not 0<=y+dy<16 else 1)
assert other=={ij:v[:2] for ij,v in edges.items()}
# Exact rational interval sqrt and recurrence. Post-intersect cos anchors only.
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def minus(a,b):return a[0]-b[1],a[1]-b[0]
def times(a,b):
 z=[u*v for u in a for v in b];return min(z),max(z)
def scale(a,k):return times(a,(Q(k),Q(k)))
N=1<<80
def sqrt_iv(a):
 def fl(q): return math.isqrt((q.numerator*N*N)//q.denominator)
 lo=fl(a[0]);hi=fl(a[1])
 if Q(hi*hi,N*N)<a[1]:hi+=1
 assert Q(lo*lo,N*N)<=a[0] and Q(hi*hi,N*N)>=a[1]
 return Q(lo,N),Q(hi,N)
c4=sqrt_iv((Q(1,2),Q(1,2))); c2=sqrt_iv(scale(plus((Q(1),Q(1)),c4),Q(1,2))); c1=sqrt_iv(scale(plus((Q(1),Q(1)),c2),Q(1,2)))
# Instead of long recurrence, independently evaluate first quadrant via angle addition using sin cos products
# use prescribed Chebyshev recurrence for same directed grid, verify exact quadrant symmetries.
cs=[(Q(1),Q(1)),c1]
for m in range(2,17):
 iv=minus(scale(times(c1,cs[-1]),2),cs[-2]); cs.append((max(Q(-1),iv[0]),min(Q(1),iv[1])))
assert cs[8][0]<=0<=cs[8][1] and cs[16][0]<=-1<=cs[16][1] and all(x<=y for x,y in cs)
for m in range(17):
 u,v=cs[m]; r,s=cs[16-m]; assert max(u,-s)<=min(v,-r)
def cos(m):m=m%32;return cs[min(m,32-m)]
modes=[]
for ix,iy in product(range(16),repeat=2):
 cx=cos(2*ix);cy=cos(2*iy+1)
 modes.append(plus(scale(plus(cx,cy),-2),times(cx,cy)))
f=2*sum(sorted(x[0] for x in modes)[:107]);g=2*sum(sorted(x[1] for x in modes)[:107]);assert 0<=g-f<Q(256,10**12)
gain=L-f/256
out=dict(source=pins['source.json'],pins=pins,donors=[ma,mb],density='107/128',tA=str(a),tB=str(b),floorA=str(lA),floorB=str(lB),wA=str(w),chord=str(l),ticks=ticks,lower_per_site=str(L),lower_total=str(256*L),free_lower=str(f),free_upper=str(g),gain_per_site=str(gain),primary_pass=gain>=Q(1,20),counts=counts,congruences=2*1024*256,rounding_scope='inherited bounded rounding; no new PSD replay',failed_pin='archive-shapes.py omitted a5a in first guard; actual bytes match correct immutable pin')
Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
print('lower_total',256*L,'free lower',float(f),'width',float(g-f),'gain/site',float(gain),'pass',out['primary_pass'])
