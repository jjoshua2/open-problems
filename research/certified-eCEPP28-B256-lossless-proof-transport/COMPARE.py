#!/usr/bin/env python3
"""Publication-only exact crosscomparison of independently frozen A/B raw outputs, no producer imports."""
import base64,csv,hashlib,json
from fractions import Fraction as F
from pathlib import Path as P
T=P('/tmp');tag='eCEPP28-B256-distinct-production'
A=T/(tag+'-LaneA-actual-20270102');B=T/(tag+'-LaneB-actual-20270102')
R=T/(tag+'-root-native-20270102');I=T/(tag+'-common-source-20270102')
O=T/(tag+'-publication-20270102')
def H(b):return hashlib.sha256(b).hexdigest()
def j(p):return json.loads(p.read_bytes())
def can(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)+'\n').encode()
def wr(p,b):
 with p.open('xb') as f:f.write(b)
 assert p.read_bytes()==b
def endpoints(e,key):
 tag='$p' if key=='U_physical_interval' else '$t'
 q=e['skeleton']['proof'][key]
 assert set(q)=={tag} and type(q[tag]) is int and 0<=q[tag]<e['interval_count']
 data=base64.b64decode(e['stream'],validate=True)
 assert len(data)==128*e['interval_count'] and base64.b64encode(data).decode('ascii')==e['stream']
 o=128*q[tag];d=(2**256)*(e['factor'] if tag=='$p' else 1)
 v=[F(int.from_bytes(data[o+i:o+i+64],'big',signed=True),d) for i in (0,64)]
 assert v[0]<=v[1];return v
def check_final(p):
 raw=(p/'TARGET-FINAL.sha256').read_bytes();m={}
 for l in raw.decode('ascii').splitlines():
  d,k=l.split('  ');assert k not in m;m[k]=d
 assert len(m)==177 and set(p.iterdir())=={p/k for k in m}|{p/'TARGET-FINAL.sha256'}
 assert all(H((p/k).read_bytes())==d for k,d in m.items())
 return H(raw)
def ceil_tick(v):
 q=v*10**10;return F(-((-q.numerator)//q.denominator),10**10)
def ivstr(v):return [str(x)for x in v]
af,bf=check_final(A),check_final(B)
assert af=='f9476e94c0324f54991075625458f167988bf11a997787f01a1726aa37be994f'
assert bf=='5c05e9c3bd690e50063ddd9cba20ca95ac0a104a2c58c6a0b06054204783edb9'
for l,f in [('A',af),('B',bf)]:
 rp=j(R/l/'TARGET-REVIEW-PIN.json');assert rp['status']=='PASS' and rp['final_sha']==f and rp['sha']==H((R/l/'TARGET-REVIEW.md').read_bytes())
sa,sb=j(A/'TARGET.json'),j(B/'TARGET.json')
assert sa['status']==sb['status']=='PASS' and len(sa['rows'])==len(sb['rows'])==sa['qualified_count']==sb['qualified_count']==sa['negative_count']==sb['negative_count']==28
ro=j(I/'ROSTER.json');lower={v['instance']:v for v in csv.DictReader(open(I/'CURRENT-LOWER.csv'))}
upper={x.split('|')[1].strip().strip(chr(96)).split()[0] for x in (I/'CURRENT-UPPER.md').read_text().splitlines() if x.startswith('|') and x.split('|')[1].strip()}
out=[];donors=None;hullmax=F(0);trial_widths=[F(0),F(0)]
for i,(u,v) in enumerate(zip(sa['rows'],sb['rows'])):
 xa=(A/f'ROW-{i}.json').read_bytes();xb=(B/f'ROW-{i}.json').read_bytes();a=json.loads(xa);e=json.loads(xb);b=e['skeleton']
 assert can(a)==xa and can(e)==xb
 for z,row,bb in [(u,a,xa),(v,b,xb)]:
  assert z['row_sha']==H(bb) and z['bytes']==len(bb) and all(z[k]==row[k] for k in ('id','status','upper_total','upper_physical','negative'))
 keys=set(a)-{'proof','paired_donor_sha'}
 assert set(a)==set(b) and all(type(a[k])is type(b[k]) and a[k]==b[k] for k in keys)
 k='nocpp' if i%2==0 else 'cpp';pair=ro['pairs'][i//2];r=pair[k];l=lower[a['id']];f=a['factor']
 assert r['id']==a['id'] and r['source_git']==a['source_git'] and r['source_sha']==a['source_sha'] and a['id'] not in upper and f==int(l['storage_per_physical_factor'])==(1 if a['model']=='Atom' else a['N'])
 assert F(l['physical_lower_exact'])==F(a['active_lower']) and F(l['storage_total_lower_exact'])==F(a['raw_lower'])==f*F(a['active_lower'])
 ep=F(a['upper_total']);assert F(a['raw_lower'])<=ep<0 and ep/f==F(a['upper_physical']) and (ep*10**10).denominator==1 and a['negative'] is True and a['lower_sanity'] is True
 rec=dict(id=a['id'],index=i,kind=a['kind'],N=a['N'],N_up=a['N_up'],N_dn=a['N_dn'],factor=f,source_git=a['source_git'],source_sha=a['source_sha'],active_lower=a['active_lower'],raw_lower=a['raw_lower'],upper_total=a['upper_total'],upper_physical=a['upper_physical'],A_row_sha=H(xa),B_wire_sha=H(xb),B_legacy_sha=e['legacy_sha'],A_bytes=len(xa),B_bytes=len(xb),negative=True)
 if k=='nocpp':
  assert a['kind']==b['kind']=='VARIATIONAL-TRIAL' and a['paired_donor_id'] is b['paired_donor_id'] is a['paired_donor_sha'] is b['paired_donor_sha'] is None
  ia=list(map(F,a['proof']['U_total_interval']));ib=endpoints(e,'U_total_interval')
  pa=list(map(F,a['proof']['U_physical_interval']));pb=endpoints(e,'U_physical_interval')
  assert pa==[x/f for x in ia] and pb==[x/f for x in ib]
  hull=[min(ia[0],ib[0]),max(ia[1],ib[1])]
  assert max(ia[0],ib[0])<=min(ia[1],ib[1]) and hull[1]-hull[0]<=F(1,10**8)
  assert ceil_tick(ia[1])==ceil_tick(ib[1])==ceil_tick(hull[1])==ep
  rec.update(A_interval_total=ivstr(ia),B_interval_total=ivstr(ib),common_hull_total=ivstr(hull),common_hull_width_total=str(hull[1]-hull[0]),common_hull_physical=ivstr([x/f for x in hull]))
  hullmax=max(hullmax,hull[1]-hull[0]);trial_widths[0]=max(trial_widths[0],ia[1]-ia[0]);trial_widths[1]=max(trial_widths[1],ib[1]-ib[0])
  donors=(a['id'],H(xa),e['legacy_sha'],H(xb),ep)
 else:
  assert donors is not None and a['kind']==b['kind']=='OPERATOR-ORDER-UPPER-ONLY' and e['interval_count']==e['template_count']==0 and e['stream']==''
  for row,ds in [(a,donors[1]),(b,donors[2])]:
   assert row['paired_donor_id']==donors[0] and row['paired_donor_sha']==row['proof']['donor_row_sha']==ds and row['proof']['direction']=='E_CPP<=E_noCPP' and row['proof']['no_cpp_evaluation'] is True
   assert not ({'U_total_interval','U_physical_interval'}&set(row['proof']))
  assert donors[2]!=donors[3] and ep==donors[4]
  rec.update(donor_id=donors[0],A_donor_legacy_sha=donors[1],B_donor_legacy_sha=donors[2],B_donor_wire_sha=donors[3])
 out.append(rec)
assert len(out)==28 and len({x['id'] for x in out})==28
result=dict(status='PASS',claim_commit=sa['claim_commit'],A_final_sha=af,B_final_sha=bf,rows=out,qualified_count=28,negative_count=28,noCPP_count=14,CPP_order_only_count=14,max_common_hull_width_total=str(hullmax),max_A_trial_width_total=str(trial_widths[0]),max_B_trial_width_total=str(trial_widths[1]))
wr(O/'CROSSCOMPARE.json',can(result))
cols=['id','kind','N','N_up','N_dn','factor','source_git','source_sha','active_lower','raw_lower','upper_total','upper_physical','A_row_sha','B_wire_sha','B_legacy_sha']
import io
buf=io.StringIO(newline='');w=csv.DictWriter(buf,fieldnames=cols,lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(out);wr(O/'ROWS.csv',buf.getvalue().encode())
print(json.dumps({k:v for k,v in result.items() if k!='rows'},sort_keys=True))
print('A bytes',sum(z['A_bytes']for z in out),'B bytes',sum(z['B_bytes']for z in out))
print('CROSSCOMPARE SHA',H((O/'CROSSCOMPARE.json').read_bytes()),'ROWS SHA',H((O/'ROWS.csv').read_bytes()))
