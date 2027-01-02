from pathlib import Path
from fractions import Fraction as F
import hashlib,json,csv
tag='eCEPP28-B256-distinct-production-';tmp=Path('/tmp');I=tmp/(tag+'common-source-20270102');R=tmp/(tag+'root-native-20270102')
H=lambda b:hashlib.sha256(b).hexdigest()
h=lambda p:H(p.read_bytes())
git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
J=lambda p:json.loads(p.read_bytes())
a=I/'CURRENT-UPPER.md';p=tmp/'eCEPP28-B256-upper-registry-publication.md';b=p.read_bytes();old=a.read_bytes()
assert git(old)=='01e42e9667e9b75944f90de8eb7af35973e69eaa' and b.startswith(old)
assert H(b)=='ea967bfc3d740505c7e1eb6ca731f0af7212d59354de2bb212fb0cde9ab40c9e' and git(b)=='a06a8b88053383503966f9c2dd5d1d34dc202ded'
new=[x.split('|')[1:-1]for x in b[len(old):].decode().splitlines()if x.startswith('| ')][1:]
new=[list(map(str.strip,x))for x in new];assert len(new)==28 and all(len(x)==6 for x in new)
ledger=(I/'CURRENT-LOWER.csv').read_bytes();assert git(ledger)=='e8f8566293a7b74728568867b4732eda69a91fd4'
lo={r['instance']:r for r in csv.DictReader(ledger.decode().splitlines())};assert len(lo)==1868
ro=J(I/'POSTCLAIM-AUDIT.json')['source_rows'];assert len(ro)==28
P={l:tmp/(tag+f'Lane{l}-actual-20270102')for l in 'AB'}
s={};pins={}
for l in 'AB':
 d=P[l];r=R/l;pin=J(r/'TARGET-REVIEW-PIN.json');pins[l]=pin
 assert pin['status']=='PASS' and pin['sha']==h(r/'TARGET-REVIEW.md') and pin['native_sha']==h(r/'TARGET-NATIVE.json') and pin['actor_sha']==h(r/'TARGET-ACTOR-OBSERVED.json') and pin['root_receipt_sha']==h(r/'TARGET-root-receipt.json') and pin['final_sha']==h(d/'TARGET-FINAL.sha256')
 m={n:v for v,n in (x.split('  ') for x in (d/'TARGET-FINAL.sha256').read_text().splitlines())}
 assert len(m)==177 and all(h(d/k)==v for k,v in m.items())
 s[l]=J(d/'TARGET.json');assert s[l]['status']=='PASS' and s[l]['qualified_count']==s[l]['negative_count']==28
 assert J(r/'TARGET-NATIVE.json')['native_exit']==J(r/'TARGET-ACTOR-OBSERVED.json')['exit_code']==0
 assert pin['sha']==('fa9d9e17c682e0d6300f261388b2db842c9af5d7b88305e607b41f11a7a4798d' if l=='A' else '1317dedfd089b0b236d513c5609de24ecbd765c883d6a429f914e55bd427d51a')
decoder=I/'INDEPENDENT-DECODER.py';assert h(decoder)=='a9e4d29694f6f8e33cbe56b4bd57863ad4f9e2967b1610de8c54180b47fec67e'
env={'__name__':'readback_cross_only'};exec(compile(decoder.read_bytes(),'<reviewed pure decoder>','exec'),env);symbolic=(I/'CODEC-SYMBOLIC.json').read_bytes()
last={};maxwidth=F(0)
for i,(ref,entry,sa,sb) in enumerate(zip(ro,new,s['A']['rows'],s['B']['rows'])):
 id=ref['id'];cpp=ref['kind']=='cpp';assert id==entry[0]==sa['id']==sb['id'] and len([x for x in old.decode().splitlines()if x.startswith('| '+id+' |') or x.startswith('| `'+id+'` |')])==0
 aa,bb=[(P[l]/f'ROW-{i}.json').read_bytes()for l in 'AB']
 A=json.loads(aa);B,br=env['decode'](symbolic,bb,cpp,id)
 for l,v,raw,summary in [('A',A,aa,sa),('B',B,bb,sb)]:
  assert summary['row_sha']==H(raw) and summary['bytes']==len(raw) and summary['status']==v['status']=='PASS' and summary['negative'] is v['negative'] is True
  assert F(summary['upper_total'])==F(v['upper_total']) and F(summary['upper_physical'])==F(v['upper_physical'])
  assert v['id']==id and v['source_git']==ref['source_git'] and v['source_sha']==ref['source_sha'] and v['factor']==ref['factor'] and F(v['active_lower'])==F(ref['lower']) and F(v['raw_lower'])==F(ref['raw_lower'])
  for k in ('main','pin'):
   f=P[l]/f"SOURCE-{ref['index']}-{ref['kind']}-{k}.json";r=f.read_bytes();assert H(r)==ref['source_sha'] and git(r)==ref['source_git'] and len(r)==ref['bytes']
  factor=1 if v['model']=='Atom' else v['N'];assert factor==ref['factor']==int(lo[id]['storage_per_physical_factor'])
  assert F(lo[id]['physical_lower_exact'])==F(ref['lower'])==F(entry[4])<=F(entry[1])<0 and F(lo[id]['storage_total_lower_exact'])==F(ref['raw_lower'])==factor*F(ref['lower']) and lo[id]['proof_key']==ref['proof']
  assert F(v['upper_total'])==F(entry[2])==factor*F(entry[1])==factor*F(v['upper_physical']) and v['lower_sanity'] is True
 assert all(A[k]==B[k] for k in ('id','model','N','N_up','N_dn','Q','heavy_Z','core','element','nH','source_git','source_sha','variant','factor','active_lower','raw_lower','geometry_tokens','upper_physical','upper_total','negative','lower_sanity','status','kind','paired_donor_id'))
 assert entry[5]=='[Proof](research/certified-eCEPP28-B256-lossless-proof-transport/RESULT.md)'
 if not cpp:
  assert entry[3]=='Normalized fixed noCPP Gaussian trial' and A['kind']==B['kind']=='VARIATIONAL-TRIAL'
  x,y=[tuple(map(F,v['proof']['U_total_interval']))for v in (A,B)];assert max(x[0],y[0])<=min(x[1],y[1]) and max(x[1],y[1])-min(x[0],y[0])<=F(1,10**8)
  maxwidth=max(maxwidth,max(x[1],y[1])-min(x[0],y[0]));end=max(x[1],y[1]);assert F(entry[2])==F(-(-end.numerator*10**10//end.denominator),10**10)
  last=dict(A=A,B=B,ah=H(aa),bh=H(bb),bl=br['legacy_sha'])
 else:
  assert entry[3]=='Matched nonpositive CPP operator-order transfer; no CPP trial energy' and A['kind']==B['kind']=='OPERATOR-ORDER-UPPER-ONLY'
  for v,l,digest in [(A,'A',last['ah']),(B,'B',last['bl'])]:
   z=v['proof'];assert v['paired_donor_id']==last[l]['id'] and v['paired_donor_sha']==z['donor_row_sha']==digest and F(v['upper_total'])==F(last[l]['upper_total']) and z['direction']=='E_CPP<=E_noCPP' and z['no_cpp_evaluation'] is True and z.get('cpp_evaluated',False) is False and 'U_total_interval' not in z
  assert B['paired_donor_sha']!=last['bh']
print('PASS exact prefix +28 negative first uppers, 14 interval overlaps common hull max',str(maxwidth),'registry Git',git(b))
