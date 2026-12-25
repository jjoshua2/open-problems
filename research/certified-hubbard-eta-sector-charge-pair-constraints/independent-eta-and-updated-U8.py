from fractions import Fraction as F
from pathlib import Path
import hashlib,json
p=Path('qmbl_hubbard_doublon_transfer_final')
reg=json.loads((p/'registry_rows.json').read_text());raw=(p/'registry_snapshot.md').read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==reg['registry_blob']
assert reg['rows']==[r for r in raw.decode().splitlines()if 'Hubbard/square_inf'in r]
def frac(s):return F(s.strip().replace('−','-').split('=')[0])
anchors={}
for row in reg['rows']:
 r=[s.strip()for s in row.strip('|').split('|')];n,U=map(F,r[0].split('_')[-2:]);a=anchors.setdefault((n,U),[None,None]);a[0]=frac(r[1]) if a[0]is None else max(a[0],frac(r[1]))
 src=(p/'official'/f"{r[0].split('/')[1]}.json").read_bytes();blob=hashlib.sha1(f'blob {len(src)}\0'.encode()+src).hexdigest();assert blob in r
 j=json.loads(src,parse_float=F);assert j['params']=={'U':U,'n':n}and j['model']=='Hubbard'and j['lattice']=='square'and j['boundary']=='TDL' and j['n_sites']=='inf' and j['instance_id']==r[0]
 if r[-1]==blob:
  e=frac(r[2]);e=min(e,frac(r[3]))if len(r)==5 and U in (4,8)and n in (F(3,4),F(4,5),F(7,8))else e
  a[1]=e if a[1]is None else min(a[1],e)
free=[(F(r['n']),F(r['mu']),F(r['lower']))for r in json.loads((p/'kinetic_floors.json').read_text())]+[(F(1),F(0),F(-81057,50000))]
D={r['id']:r for r in json.loads((p/'derived.json').read_text())};recs=json.loads((p/'eta_bounds.json').read_text())
def lines(n,U,anchor):
 A={m:(L-U*m/2,E-U*m/2 if E is not None else None)for(m,V),(L,E)in anchor.items()if U==V};A[F(0)]=F(0),F(0)
 G=[(K-mu*m,mu-U/2,F(0),n)for m,mu,K in free]
 for m,(L,E)in A.items():
  G.append((L,F(0),F(0),min(m,n)))
  for q,(Lq,Eq)in A.items():
   if Eq is None:continue
   if q>m:
    s=(Eq-L)/(q-m);G.append((L-s*m,s,F(0),min(m,n)))
   if q<m:
    s=(L-Eq)/(m-q);G.append((L-s*m,s,m,n))
 return G
def cutoff(a,s,lo,hi,E):
 if lo>hi:return None
 if a+s*hi>E:return hi
 if s>=0:return None
 t=(E-a)/s
 k=(t.numerator*10**7)//t.denominator-1;b=F(k,10**7)
 return b if lo<=b<=hi and a+s*b>E else None
for row in recs:
 n,U,E=map(F,[row['density'],row['U'],row['upper']]);assert anchors[n,U][1]==E
 g=E-U*n/2;G=lines(n,U,anchors);b=F(row['eta_ladder_density']);a,s=map(F,[row['eta_affine_intercept'],row['eta_affine_slope']]);assert any((x,y)==(a,s)and lo<=b<=hi for x,y,lo,hi in G)
 opts=[cutoff(x,y,lo,hi,g)for x,y,lo,hi in G];assert b==max(x for x in opts if x is not None)
 margin=a+s*b-g;assert 0<=b<n and margin==F(row['eta_sector_gap'])>0
 d=F(D[row['id']]['D_upper']);lo=F(D[row['id']]['D_lower']);x=(n-b)/2
 assert x<=d and row['eta_selected']=='ladder' and x==F(row['eta_excess_upper'])==F(row['eta_ladder_bound']) and F(row['eta_pair_upper'])==x*(x+1-n)
 assert F(row['any_onsite_phase_pair_upper'])==(1-n/2)*d and F(row['nonzero_q_charge_structure_upper'])==min(n*n,(1-n)**2+2*d) and F(row['normalized_spin_z_structure_upper'])==n*(n-2*lo)
print('PASS all 22 original exact eta line domains/strict roots/selection, pair charge spin observables')
# New independently audited U8 upper; old proof remains valid. Update all affected eta anchors,
# conservative retained original D bounds; optional stronger D upper from same secants.
new=dict(anchors)
for r in json.loads(Path('qmbl_U8_boundary_gate/registry_rows.json').read_text()):
 n=F(r['density']);assert F(r['prior_upper'])==anchors[n,F(8)][1];new[n,F(8)]=[anchors[n,F(8)][0],F(r['new_upper'])]
out=[]
for row in recs:
 n,U=F(row['density']),F(row['U'])
 if U!=8:continue
 E=new[n,U][1];g=E-U*n/2;opts=[]
 for a,s,lo,hi in lines(n,U,new):
  b=cutoff(a,s,lo,hi,g)
  if b is not None:opts.append((b,a+s*b-g,a,s))
 b,margin,a,s=max(opts);assert b<n and margin>0
 x=(n-b)/2;old=F(row['eta_pair_upper']);assert x*(x+1-n)<=old
 o=dict(id=row['id'],density=str(n),U=str(U),upper=str(E),b=str(b),gap=str(margin),a=str(a),s=str(s),eta_pair=str(x*(x+1-n)),prior_eta=str(old))
 if x*(x+1-n)<old:out.append(o)
 print('U8 updated',row['id'],'eta',float(old),'->',float(x*(x+1-n)))
print('NEW_ROWS',json.dumps(out,sort_keys=True))
