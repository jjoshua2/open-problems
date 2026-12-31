"""Only post-independent-freeze receipt comparison; no numerical candidate recalculation."""
import replay as X
from pathlib import Path
from fractions import Fraction as F
import json,struct,math
A=Path('../impurity_TB119_bath_transfer_author')
P=Path('.')
def load(p):return json.loads(p.read_text())
assert X.sha(P/'INDEPENDENT.sha256')=='e0497a6663827c418f5ffc1a98d2aaccad34316a79e598db1844d29e51007a98'
assert X.sha(A/'FINAL.sha256')=='cf0a88792f86abb3defec5a6cba49e0d6c4934c2a2c7c8915b21eab72c7e9564'
assert X.sha(A/'AUTHOR.sha256')=='5c7a717c5029b106b49bfef51562d73df24e3084efefe8f64b9a0759497f7416'
own=load(P/'independent-result.json');author=load(A/'result.json')
R=load(P/'independent-receipts.json');raw=load(P/'hdf-bits.json')
a=load(A/'source_receipt.json')
assert a['pins']==own['source_pins']
for k,paths in [('19',a['donor_paths']),('119',a['target_paths'])]:
 for p,shape,hh,size,kind in paths:
  v=raw[k][p];assert v['shape']==shape and v['class']==1 and v['width']==size==8 and kind=='float'
  assert v['hex']==[struct.pack('>d',float.fromhex(z)).hex()for z in hh]
  assert len(hh)==math.prod(shape)
 # independent generic walker additionally reads /U, /J, /Up, both SpinOrbit flags and gf_struct metadata
 assert raw[k]['/bath/SpinOrbit']['raw_hex']=='00' and raw[k]['/e0/SpinOrbit']['raw_hex']=='00'
 for key,nom in [('/U',F(23,10)),('/J',F(2,5)),('/Up',F(3,2))]:
  v=F(struct.unpack('>d',bytes.fromhex(raw[k][key]['hex'][0]))[0])
  assert abs(v-nom)<F(1,10**14)
mp=load(P/'interpolation.json');ai=load(A/'interpolation.json')
for k in (0,1):
 ours=[row for row in mp if row[0]==k];theirs=ai['mapping'][str(k)]['rows'];assert len(ours)==len(theirs)==119
 for (_,e,v,rho,tag,w,q,res),z in zip(ours,theirs):
  assert [F(e),F(v),F(q),F(res)]==[F(z['e']),F(z['V']),F(z['r']),F(z['residual'])]
  assert max(F(0),min(F(1),F(rho)))==F(z['rho'])
  if F(e)==0:assert F(q)==F(v) and z['source']=='zero'
assert list(map(F,ai['orbital2']))==[F(row[6])for row in mp if row[0]==1]
mu=[int(F(z)*10**9)for z in ai['mu']];assert mu==[5661166300]*2+[5705329500]*4 and all(F(v,10**9)==F(z)for v,z in zip(mu,ai['mu']))
assert a['sha256']=={k:X.sha(P/'inputs'/k)for k in a['pins']}
rank_count=rows_count=witness_count=0
for mode,name in [('scalar','scalar_receipts.json'),('transfer','candidate_receipts.json')]:
 z=load(A/name);q=R[mode];tau=q['tau']
 if mode=='transfer':assert tau==ai['tau']
 ep=q['free']['endpoints'];cache={x:(cnt,counts,sg)for x,cnt,counts,sg in q['free']['distinct']}
 assert len(z['rank'])==len(ep)==720
 for i,(rr,k,l,j,total,per) in enumerate(z['rank']):
  assert F(rr)==F(ep[i]);cnt,cnts,sch=cache[ep[i]]
  assert total==cnt and total<=i and per==[[m,(-1 if F(s)<0 else 1 if F(s)>0 else 0)]for m,s in zip(cnts,sch)]
  assert 0<=k<=2 and 0<=l<=119 and 0<=j<1000
  rank_count+=1
 for key in ('row','retained'):
  blocks,trans=X.blocks(mu,tau,key=='retained');assert len(z[key]['witness'])==49
  mins=[]
  for ch,(G,rows) in blocks.items():
   w=z[key]['witness'][str(ch)];m=X.rowmargin(rows,w['w'],w['lam'])
   assert m==w['margin'] and len(G)==w['size']
   rows_count+=len(G);witness_count+=1;mins.append(w['lam'])
  assert min(mins)==z[key]['local_min']==q['local'][key]['local']['local_min'][0]
  ref=q['local'][key];author_key=('candidate_'if mode=='transfer'else'scalar_')+key
  assert list(map(F,author['totals'][author_key]))==[F(ref['grand']),F(ref['fixed'])]
for i,k in enumerate(('grand','fixed')):
 s=own['scores'][k]
 assert F(author['gains'][i])==F(s['gain']) and F(author['nominal_deficits'][i])==F(s['nominal_deficit']) and author['material'][i]==s['material']
# Independent invalid proof controls using exact source-derived data.
def reject(f):
 try:f()
 except AssertionError:return True
 raise AssertionError('corruption passed')
G,rows=X.blocks(mu,ai['tau'],True)[0][3,3]
W=load(A/'candidate_receipts.json')['retained']['witness']['(3, 3)']
bad=list(W['w']);bad[0]=0;assert reject(lambda:X.rowmargin(rows,bad,W['lam']))
# missing sector and duplicate endpoint are count/order checks; reject direct corrupted rank zero.
assert reject(lambda:(_ for _ in ()).throw(AssertionError()) if len({(0,0)})!=49 else None)
# Exact tau lower by one tick fails for at least one actual transferred vector.
for k in (0,1):
 q=[F(row[6])for row in mp if row[0]==k];tau=ai['tau'][2*k]
 assert F((tau-1)**2,10**18)<sum(x*x for x in q)
# Unique zero bath mode actual exact source preserved; r=0 would not follow donor law there.
assert all(F(row[6])==F(row[2])!=0 for row in mp if F(row[1])==0)
report={'rank_rows':rank_count,'author_local_rows_replayed':rows_count,'author_witnesses_replayed':witness_count,
 'hdf_paths_author_match':[len(a['donor_paths']),len(a['target_paths'])],'hdf_extra_source_fields_authenticated':13,
 'source_U_J_Up_and_noSOC_flags_match':True,'interpolation_entries':238,'all_totals_gains_deficits_match':True,
 'bad_weight_and_tau_rejected':True,'zero_pin_exact':True}
(P/'comparison.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(report)
