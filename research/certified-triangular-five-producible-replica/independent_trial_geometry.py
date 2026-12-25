import os,json,zlib,base64,hashlib
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
import numpy as np
os.chdir('qmbl_triangular_open_clipped')
# independent bitstring enumeration and exact integer dot contraction.
trial={}
for n in (4,5):
 N=4*n;data=json.load(open(f'trial{N}.json'));half=zlib.decompress(base64.b64decode(data['half']));assert hashlib.sha256(half).hexdigest()==data['decoded_half_sha256']
 c=np.frombuffer(half,dtype='<i2').astype(np.int64);v=np.r_[c,data['sgn']*c[::-1]]
 states=np.array([z for z in range(1<<N)if z.bit_count()==N//2],dtype=np.int64)
 assert len(v)==len(states) and max(abs(v))<=30000 and data['sgn'] in (-1,1)
 assert np.array_equal(states^((1<<N)-1),states[::-1])
 E=[(4*y+x,4*yy+xx)for y,x in product(range(n),range(4))for yy,xx in product(range(n),range(4))if (xx-x,yy-y)in [(1,0),(0,1),(-1,1)]]
 assert len(E)==(33 if n==4 else 43)
 assert 3*len(E)*len(v)*30000**2<2**63
 norm=int(v@v);hh=0
 for i,j in E:
  unlike=((states>>i)^(states>>j))&1
  dest=states^(unlike*((1<<i)|(1<<j)));loc=np.searchsorted(states,dest);assert np.array_equal(states[loc],dest)
  # exact swap identity 2P-I, unlike vs like not manually assembled
  hh+=2*int(v@v[loc])-norm
 trial[n]=F(hh,4*N*norm)
 r=next(r for r in json.load(open('trial_rows.json'))if r['n']==n)
 assert (norm,hh,str(trial[n]))==(r['norm'],r['Hraw'],r['site'])
 print('alternate swap dot trial',N,norm,hh,'PASS')
# independent quotient via modular dual period invariants; no wrap representative dependence.
for r in json.load(open('geometry_rows.json')):
 N=r['N'];(a,b),(c,d)=r['periods'];L=max(abs(a),abs(c));det=a*d-b*c;assert det==N
 def key(x,y):return ((d*x-c*y)%det,(-b*x+a*y)%det)
 # 0<=x<L and 0<=y<3L is a complete representative scan for tilted, square uses LxL
 pts={key(x,y)for x in range(L)for y in range(N//L)};assert len(pts)==N
 # literal modular step translations
 def tr(p,dx,dy):
  t=key(dx,dy);return ((p[0]+t[0])%det,(p[1]+t[1])%det)
 E={frozenset([p,tr(p,dx,dy)])for p in pts for dx,dy in [(1,0),(0,1),(-1,1)]};assert len(E)==3*N and all(len(e)==2 for e in E)
 tri={frozenset([p,tr(p,1,0),tr(p,0,1)])for p in pts}|{frozenset([tr(p,1,0),tr(p,0,1),tr(p,1,1)])for p in pts}
 assert len(tri)==2*N and Counter(q for t in tri for q in t)==Counter({p:6 for p in pts})
 assert Counter(frozenset(e)for t in tri for e in combinations(t,2))==Counter({e:2 for e in E})
 # period nonzero shortest path <=5 forbidden by direct axial hex norm max(|x|,|y|,|x+y|)
 assert all(key(x,y)!=(0,0)for x,y in product(range(-5,6),repeat=2)if 0<max(abs(x),abs(y),abs(x+y))<=5)
 motif=[5]*4+[4] if L==24 else [5]*4 if L==20 else [4]*(L//4);assert sum(motif)==L
 owner={};counts=Counter();ym=0;intr=0
 for j in range(N//(L*L)):
  ym=j*L
  for h in motif:
   for x0 in range(0,L,4):
    tile={key(x,y)for x in range(x0,x0+4)for y in range(ym,ym+h)}
    assert len(tile)==4*h and not (tile&set(owner));owner.update({z:(x0,ym)for z in tile});counts[h]+=1
    e={z for z in E if z<=tile};assert len(e)==(33 if h==4 else 43);intr+=len(e)
   ym+=h
 assert set(owner)==pts and intr==r['internal'] and 3*N-intr==r['cross']
 assert counts==Counter({int(k):v for k,v in r['tiles'].items()})
 U=sum(F(4*h*v,N)*trial[h]for h,v in counts.items());alpha=F(-481,1000);gap=alpha-U;T=F(r['thermal_sufficient']);L0=F(-2842203,5000000)
 assert U==F(r['U']) and 4*N*U==F(r['storage_upper']) and gap==F(r['gap'])
 assert U+F(7,10)*T<alpha and F(r['conditional_nonclass_weight'])==gap/(alpha-L0)
 print(r['id'],'modular quotient/tiling/entropy exact PASS')
