import json,hashlib,csv
from fractions import Fraction as F
from pathlib import Path as P
T=P('/tmp');root=T/'Shastry9-root-native-20270102'
def d(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):return json.loads(p.read_bytes())
def canon(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def stage(l):return T/f'Shastry9-Lane{l}-actual-20270102'
def check(l):
 s=stage(l);r=root/l;t=j(s/'TARGET.json');f=d(s/'TARGET-FINAL.sha256');pin=j(r/'TARGET-REVIEW-PIN.json');assert pin==dict(status='PASS',lane=l,phase='target',sha=d(r/'TARGET-REVIEW.md'),final_sha=f,native_sha=d(r/'TARGET-NATIVE.json'),root_receipt_sha=d(r/'TARGET-root-receipt.json'),actor_sha=d(r/'TARGET-ACTOR-OBSERVED.json'))
 assert j(r/'TARGET-ACTOR-OBSERVED.json')['status']=='PASS' and j(r/'TARGET-DISPOSITION.json')['status']=='PASS' and t['status']=='PASS' and t['qualified_count']==9 and len(t['rows'])==9
 for name,count in [('GENERIC',59),('TARGET',75)]:
  lines=(s/f'{name}-FINAL.sha256').read_text().splitlines();assert len(lines)==count
  if name=='TARGET':assert {n for _,n in (x.split('  ',1) for x in lines)}=={p.name for p in s.iterdir()}-{'TARGET-FINAL.sha256'}
  for x in lines:
   h,n=x.split('  ',1);assert d(s/n)==h
 return t,f
A,af=check('A');B,bf=check('B');ro=j(stage('A')/'ROSTER.json');assert j(stage('B')/'ROSTER.json')==ro
out=[]
for i,z in enumerate(ro['rows']):
 a=j(stage('A')/f'ROW-{i}.json');b=j(stage('B')/f'ROW-{i}.json');assert {k:v for k,v in a.items()if k!='proof'}=={k:v for k,v in b.items()if k!='proof'}
 N=z['L']**2;u=F(a['upper_physical']);raw=F(a['upper_total']);l=F(a['active_lower']);assert N==a['N'] and a['id']==z['id'] and a['source_git']==z['official_git'] and a['source_sha']==d(stage('A')/f'SOURCE-{i}-main.json')==d(stage('B')/f'SOURCE-{i}-main.json')
 assert l==F(z['lower']['physical_lower_exact']) and F(a['raw_lower'])==F(z['lower']['storage_total_lower_exact'])==l*4*N and a['factor']==4*N and raw==u*4*N and l<=u and a['status']=='PASS'
 dN=len(a['dimers']);unused=len(a['nn'])-4*dN;J=F(a['J']);trip=max(F(0),(-F(3,4)*dN-F(3,4)*J*unused-N*u)/((2*J-1)*dN));assert F(a['triplet_lower'])==trip and 0<=trip<=1
 floor=F(-41,100) if J==F(4,5) else None;assert a['class_floor']==(str(floor) if floor is not None else None) and a['class_exclusion']==(floor is not None and u<floor)
 ha=d(stage('A')/f'ROW-{i}.json');hb=d(stage('B')/f'ROW-{i}.json');assert A['rows'][i]['row_sha']==ha and B['rows'][i]['row_sha']==hb
 out.append({k:a[k] for k in ('id','N','L','J','boundary','source_git','source_sha','active_lower','raw_lower','factor','upper_physical','upper_total','method','class_floor','class_exclusion','triplet_lower')} | {'A_row_sha':ha,'B_row_sha':hb,'dimer_count':dN,'unused_nn':unused})
assert sum(z['class_exclusion'] for z in out)==6 and sum(F(z['triplet_lower'])>0 for z in out)==7
v=dict(status='PASS',matched=9,finite_class_exclusions=6,positive_triplet_bounds=7,A_final_sha=af,B_final_sha=bf,rows=out)
p=T/'Shastry9-crosscomparison.json';p.write_bytes(canon(v));print('PASS',d(p))
