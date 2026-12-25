import tarfile,hashlib,json,io,numpy as np
from pathlib import Path
from fractions import Fraction as F
from itertools import product
p=Path('qmbl_Hubbard_U6_U12_high_upper'); tar=Path(str(p)+'.tar.gz')
assert hashlib.sha256(tar.read_bytes()).hexdigest()=='ec9f8f88a3b7094a1bef8988fa96f7966402db54a1bdb202a8ad3037b7166613'
def sha(b):return hashlib.sha256(b).hexdigest()
with tarfile.open(tar) as T:
 def get(name):return T.extractfile(f'{p.name}/{name}').read()
 for line in get('SHA256SUMS').decode().splitlines():
  h,name=line.split(maxsplit=1);name=name.strip().removeprefix('./');assert sha(get(name))==h and sha((p/name).read_bytes())==h
 man=json.loads(get('q_manifest.json'))
 for fn,h in man.items():
  q=np.load(p/fn,allow_pickle=False);assert sha(q.astype('<i2').tobytes())==h
  z=np.load(io.BytesIO(get(fn.replace('.npy','.npz'))),allow_pickle=False);assert not len(z['res_idx'])
  _,_,_,_,u,d,_=fn.replace('.npy','').split('_');u,d=int(u),int(d)
  A=np.array([i for i in range(4096)if i.bit_count()==u]);B=np.array([i for i in range(4096)if i.bit_count()==d]);assert len(q)==len(A)*len(B)
  gens=[tuple((2-i//4)*4+i%4 for i in range(12)),tuple(i//4*4+3-i%4 for i in range(12))]
  def transform(b,P):
   out=[];sg=[]
   for x in b:
    ls=[P[i]for i in range(12)if int(x)>>i&1];out.append(sum(1<<i for i in ls));sg.append((-1)**sum(a>c for j,a in enumerate(ls)for c in ls[j+1:]))
   return np.searchsorted(b,out),np.array(sg,dtype=np.int8)
  maps=[]
  for g in gens:
   a,sa=transform(A,g);b,sb=transform(B,g);maps.append(((a[:,None]*len(B)+b[None,:]).ravel(),(sa[:,None]*sb[None,:]).ravel()))
  if u==d:maps.append((np.arange(len(q)).reshape(len(A),len(B)).T.ravel(),np.ones(len(q),np.int8)))
  orbit=[np.arange(len(q))]
  for (g,sg),ph in zip(maps,z['phases']):
   assert np.array_equal(q[g],q*sg*ph)
   orbit+= [g[x]for x in orbit[:]]
  canon=np.minimum.reduce(orbit)
  # The compressed representative array contains actual coefficients at minima, no assumptions.
  assert np.array_equal(z['reps'],q[np.unique(canon)])
  print('frozen seed',fn,h,'orbit reps',len(z['reps']),'PASS')
 case=json.loads(get('registered_upper.json'))
 kinds={}
 for r in case:
  n,U=F(r['density']),r['U'];name=f'square_inf_{float(n):g}_{U}.json';b=get('official/'+name);m=json.loads(b)
  assert m['n_sites']=='inf'and m['boundary']=='TDL'and m['params']=={'U':U,'n':float(n)}
  assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==r['source_git_blob']
  if (U,n)==(6,F(4,5)):
   A0=json.loads(get('pair_large_6_54_55_relax.certified.json'));B0=json.loads(get('pair_large_6_55_55_relax.certified.json'));weights=[F(4,5),F(1,5)];records=[A0,B0]
  elif U==6:weights=[F(1)];records=[json.loads(get('pair_large_6_55_65_relax.certified.json'))]
  else:weights=[F(1)];records=[json.loads(get('pair_large_12_55_65_relax.certified.json'))]
  e=sum(w*F(v['exact'])for w,v in zip(weights,records));upper=F(r['upper']);assert e<=upper
  assert sum(w*F(sum(v['total']),24) for w,v in zip(weights,records))==n
  totals=tuple(sum(c[int(f)^i]for c,f in zip(r['tile_counts'],r['spin_flip']))for i in (0,1))
  assert totals[0]==totals[1] and F(sum(totals),r['unitcell_sites'])==n
  d0=F(r['strict_doublon_lower']);floor=-4*(1-n);delta=floor-upper;rem=delta+min(U-8,0)*d0;assert rem>0 and rem*rem>128*n*d0
  assert rem*rem-128*n*d0==F(r['strict_comparison_margin_squared'])
  print('registered',r['instance'],'energy',str(e),'upper',str(upper),'spin counts',totals,'strict d bound',str(d0),'squared margin',str(rem*rem-128*n*d0),'PASS')
