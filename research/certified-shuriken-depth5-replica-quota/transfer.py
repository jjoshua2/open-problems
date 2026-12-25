from geom import basis,adj,nbr
from pathlib import Path
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
import json,math,hashlib
alpha=F(-8439,20000);Lall=F(-2246893,5000000)
S=[tuple(p)for p in json.load(open('seamwork/trial_rows.json'))['S']]
def upper(path,N):
 r=json.load(open('seamwork/'+path));w=r['coeff'];G=r['G'];H=r['H'];n=sum(w[i]*w[j]*G[i][j]for i,j in product(range(len(w)),repeat=2));h=sum(w[i]*w[j]*H[i][j]for i,j in product(range(len(w)),repeat=2))
 assert n==r['norm']>0 and h==r['raw'];U=F(h,4*N*n);assert U==F(r['site'])<alpha;return U
U48=upper('general2_rows.json',48);U96=upper('periodic2_rows.json',48);U216=upper('periodic72_rows.json',72)
rows=[]
for r in json.load(open('source_receipt.json')):
 raw=Path('official/'+r['id'].replace('/','__')+'.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==r['sha']
 src=json.loads(raw);N=src['n_sites'];L=math.isqrt(N//6);assert 6*L*L==N and src['instance_id']==r['id'] and src['boundary']=='P' and src['params']=={} and src['lattice']=='shuriken'
 def wrap(p):return tuple(x%(4*L)for x in p)
 pts={wrap((x+4*i,y+4*j))for x,y in basis for i,j in product(range(L),repeat=2)};assert len(pts)==N
 def edge(p,q):return tuple(sorted((p,q)))
 E={edge(p,wrap(q))for p in pts for q in nbr(p)};assert len(E)==2*N and all(p!=q for p,q in E)
 G={p:{q for e in E if p in e for q in e if q!=p}for p in pts};assert all(len(v)==4 for v in G.values())
 T={tuple(sorted((p,a,b)))for p in pts for a,b in combinations(G[p],2)if edge(a,b)in E}
 assert Counter(p for t in T for p in t)==Counter({p:2 for p in pts})
 assert Counter(edge(p,q)for t in T for p,q in combinations(t,2))==Counter({e:1 for e in E})
 assert sum(1 if x%2 else -2 for x,y in pts)==0
 assert 4*2<4*L
 # exact block partition, x-closed on L4/L6, open on L8.
 if L==4:width=2;wrapx=True;U=U96
 elif L==6:width=3;wrapx=True;U=U216
 else:width=2;wrapx=False;U=U48
 periodx=8*width;xanchors=[0]if wrapx else list(range(0,4*L,periodx))
 assert (periodx==4*L)==wrapx
 inside=set();union=set();blocks=0
 for x0,y0 in product(xanchors,range(0,4*L,8)):
  P={(x+x0+8*i,y+y0+4*j)for x,y in S for i in range(width)for j in range(2)}
  W={wrap(p)for p in P};assert len(W)==len(P)==24*width and not union&W
  actual={edge(p,q)for p,q in E if p in W and q in W}
  expected={edge(wrap(p),wrap(q))for p,q in combinations(P,2)if any(adj(p,(q[0]+dx,q[1]))for dx in ([-4*L,0,4*L]if wrapx else [0]))}
  # Independently reconstruct literal response tile-interface graph as used in full degree2 contractor.
  tiles=[[(x+x0+8*i,y+y0+4*j)for x,y in S]for j in range(2)for i in range(width)]
  graph={};intra=set()
  for k,tt in enumerate(tiles):
   for p,q in combinations(tt,2):
    if adj(p,q):intra.add(edge(wrap(p),wrap(q)))
  assert len(intra)==18*2*width
  for a,b in combinations(range(len(tiles)),2):
   v={edge(wrap(p),wrap(q))for p in tiles[a]for q in tiles[b]if any(adj(p,(q[0]+dx,q[1]))for dx in ([-4*L,0,4*L]if wrapx else [0]))}
   if v:graph[a,b]=v
  check=intra|set().union(*graph.values())
  assert actual==expected==check and not inside&actual
  assert len(actual)==({4:88,6:132,8:84}[L])
  assert len(graph)==({4:4,6:9,8:4}[L])
  union|=W;inside|=actual;blocks+=1
 assert union==pts
 gap=alpha-U;T0=F(math.floor(gap*F(10,7)*10**6),10**6);assert gap>0 and U+F(7,10)*T0<alpha
 old4=F(-383,1000);oldring=F(-313,750)
 rows.append(dict(id=r['id'],sha=r['sha'],L=L,block_sites=24*width,blocks=blocks,periodic_x=wrapx,inside=len(inside),cross=len(E)-len(inside),U=str(U),raw_total=str(4*N*U),class_floor=str(alpha),gap=str(gap),thermal_depth5=str(T0),conditional_nonclass_weight=str(gap/(alpha-Lall)),depth4_sufficient=str(F(math.floor((old4-U)*F(10,7)*10**6),10**6)),ring_sufficient=str(F(math.floor((oldring-U)*F(10,7)*10**6),10**6))))
 print(r['id'],'blocks',blocks,'xclose',wrapx,'U',float(U),'gap',float(gap),'T depth5',float(T0),flush=True)
Path('transfer_rows.json').write_text(json.dumps(rows,indent=2)+'\n')
