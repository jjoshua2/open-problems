from geom import basis,adj,nbr,site
from pathlib import Path
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
import json,hashlib,math
seed=json.load(open('trial_rows.json'));S=[tuple(x)for x in seed['S']];assert len(S)==12
pair=json.load(open('seam_vertical_rows.json'))[0];block=json.load(open('double_rows.json'))
U24=F(pair['site']);U48=F(block['site'])
# recompute frozen exact response coefficients
for R,N in [(pair,24),(block,48)]:
 G=[[F(x)for x in z]for z in R['G']];H=[[F(x)for x in z]for z in R['H']];w=R['coeff'];n=sum(w[i]*w[j]*G[i][j]for i,j in product(range(len(w)),repeat=2));raw=sum(w[i]*w[j]*H[i][j]for i,j in product(range(len(w)),repeat=2));assert n>0
 assert raw/(4*N*n)==F(R['site'])
 if N==24:assert n==R['norm'] and raw==R['raw']
 else:assert n==F(R['norm']) and raw==F(R['Hraw'])
alpha3=F(-383,1000);alpha_ring=(4*F(-501,1000)+2*F(-1,4))/6;assert alpha_ring==F(-313,750)
Lall=F(-2246893,5000000)
rows=[]
for r in json.load(open('source_receipt.json')):
 raw=Path('official/'+r['id'].replace('/','__')+'.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==r['sha']
 src=json.loads(raw);N=src['n_sites'];L=math.isqrt(N//6);assert N==6*L*L and L in [4,6,8] and src['instance_id']==r['id'] and src['lattice']=='shuriken' and src['boundary']=='P' and src['params']=={}
 def wrap(p):return tuple(x%(4*L)for x in p)
 pts={wrap((x+4*i,y+4*j))for x,y in basis for i,j in product(range(L),repeat=2)};assert len(pts)==N and all(site(p)for p in pts)
 def ed(p,q):return tuple(sorted((p,q)))
 E={ed(p,wrap(q))for p in pts for q in nbr(p)};assert len(E)==2*N and all(p!=q for p,q in E)
 G={p:{q for edge in E if p in edge for q in edge if q!=p}for p in pts}
 assert all(len(v)==4 for v in G.values())
 T={tuple(sorted((p,a,b)))for p in pts for a,b in combinations(G[p],2)if ed(a,b)in E}
 assert Counter(p for t in T for p in t)==Counter({p:2 for p in pts})
 assert Counter(ed(p,q)for t in T for p,q in combinations(t,2))==Counter({e:1 for e in E})
 assert all(sum(x%2 for x,y in t)==2 for t in T)
 # Actual original square-core rings partition all corners; no connector-connector bond.
 squares=[{wrap((x+4*i,y+4*j))for x,y in basis[:4]}for i,j in product(range(L),repeat=2)]
 corners={p for Q in squares for p in Q};assert len(corners)==4*L*L and len(pts-corners)==2*L*L
 assert all(not (p not in corners and q not in corners) for p,q in E)
 for Q in squares:
  assert sum(p in Q and q in Q for p,q in E)==4
  assert all(sum(q in Q for q in G[p])==2 for p in Q)
 # A single alternating square vector is in kernel of triangle incidence (sharp spectral lower).
 Q=squares[0];orig={wrap(b):z for b,z in zip(basis[:4],[1,-1,1,-1])}
 assert all(sum(orig.get(p,0)for p in t)==0 for t in T)
 # No connected <=3 winding cycle on actual geometry, nearest step coordinate length<=2.
 assert 3*2<4*L
 tiles=[]
 if L==4:
  motifs=[(0,1),(8,1)]
 elif L==6:
  motifs=[(0,2),(16,1)]
 else:motifs=[(0,2),(16,2)]
 for x0,w in motifs:
  for y0 in range(0,4*L,8):
   P={(x+x0+8*i,y+y0+4*j)for x,y in S for i in range(w)for j in range(2)}
   assert len(P)==24*w
   W={wrap(p)for p in P};assert len(W)==len(P)
   actual={ed(p,q)for p,q in E if p in W and q in W}
   expected={ed(wrap(p),wrap(q))for p,q in combinations(P,2)if adj(p,q)}
   assert actual==expected and len(actual)==(40 if w==1 else 84)
   tiles.append((W,w,actual))
 union=set();inside=set()
 for W,w,A in tiles:
  assert not union&W and not inside&A;union|=W;inside|=A
 assert union==pts
 count=Counter(w for W,w,A in tiles)
 U=sum(F(len(W),N)*(U24 if w==1 else U48)for W,w,A in tiles)
 results={}
 for label,alpha in [('depth4',alpha3),('square_connector_product',alpha_ring)]:
  gap=alpha-U;assert gap>0
  T0=F(math.floor(gap*F(10,7)*10**6),10**6);assert U+F(7,10)*T0<alpha
  results[label]=dict(class_floor=str(alpha),gap=str(gap),T_sufficient=str(T0),conditional_nonclass_weight=str(gap/(alpha-Lall)))
 rows.append(dict(id=r['id'],sha=r['sha'],L=L,tiles24=count[1],tiles48=count[2],inside=len(inside),cross=len(E)-len(inside),U=str(U),raw_total=str(4*N*U),classes=results))
 print(r['id'],'tiles',dict(count),'U',float(U),'T depth4',float(F(results['depth4']['T_sufficient'])),'T square class',float(F(results['square_connector_product']['T_sufficient'])))
Path('transfer_rows.json').write_text(json.dumps(rows,indent=2)+'\n')
