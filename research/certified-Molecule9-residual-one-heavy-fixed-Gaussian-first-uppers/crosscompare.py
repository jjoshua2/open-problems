import json,hashlib
from fractions import Fraction as F
from pathlib import Path as P
T=P('/tmp');root=T/'Molecule9-root-native-20270102'
def d(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):return json.loads(p.read_bytes())
def canon(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def stage(l):return T/f'Molecule9-Lane{l}-actual-20270102'
def check(l):
 s=stage(l);r=root/l;t=j(s/'TARGET.json');f=d(s/'TARGET-FINAL.sha256')
 pin=j(r/'TARGET-REVIEW-PIN.json');assert pin==dict(status='PASS',lane=l,phase='target',sha=d(r/'TARGET-REVIEW.md'),final_sha=f,native_sha=d(r/'TARGET-NATIVE.json'),root_receipt_sha=d(r/'TARGET-root-receipt.json'),actor_sha=d(r/'TARGET-ACTOR-OBSERVED.json'))
 assert j(r/'TARGET-ACTOR-OBSERVED.json')['status']=='PASS' and j(r/'TARGET-DISPOSITION.json')['status']=='PASS' and t['status']=='PASS' and t['qualified_count']==9 and len(t['rows'])==9
 lines=(s/'TARGET-FINAL.sha256').read_text().splitlines();assert len(lines)==97 and {n for _,n in (x.split('  ',1) for x in lines)}=={p.name for p in s.iterdir()}-{'TARGET-FINAL.sha256'}
 for x in lines:
  h,n=x.split('  ',1);assert d(s/n)==h
 return t,f
A,af=check('A');B,bf=check('B')
ro=j(stage('A')/'ROSTER.json');assert j(stage('B')/'ROSTER.json')==ro
out=[]
for i,z in enumerate(ro['rows']):
 a=j(stage('A')/f'ROW-{i}.json');b=j(stage('B')/f'ROW-{i}.json')
 for k in ('id','N','N_up','N_dn','Q','heavy_Z','core','element','nH','source_git','source_sha','section_sha','ecp','variant','geometry_id','geometry_tokens','factor'):
  assert a[k]==b[k]
 g=z['model'];n=g['n_electrons'];pp=g['params']
 assert a['N']==a['factor']==b['factor']==n and a['geometry_tokens']==pp['geometry'] and a['source_git']==z['source_git'] and a['source_sha']==z['source_sha'] and a['section_sha']==z['section']['sha'] and a['geometry_id']==z['id'].split('_q0_',1)[0] and a['variant']==pp['variant']
 assert F(a['proof']['S_z'])==F(b['proof']['S_z'])==F(pp['N_up']-pp['N_dn'],2)
 assert F(a['active_lower'])==F(b['active_lower'])==F(z['lower']['physical_lower_exact']) and F(a['raw_lower'])==F(b['raw_lower'])==F(z['lower']['storage_total_lower_exact'])==n*F(a['active_lower'])
 assert a['status']==b['status']=='PASS' and a['lower_sanity'] is b['lower_sanity'] is True
 aa=tuple(map(F,a['proof']['U_total_interval']));bb=tuple(map(F,b['proof']['U_total_interval']))
 assert tuple(map(F,a['proof']['U_physical_interval']))==(aa[0]/n,aa[1]/n) and tuple(map(F,b['proof']['U_physical_interval']))==(bb[0]/n,bb[1]/n)
 lo=max(aa[0],bb[0]);hi=min(aa[1],bb[1]);assert lo<=hi and max(aa[1],bb[1])-min(aa[0],bb[0])<=F(1,10**8)
 ua=F(a['upper_total']);ub=F(b['upper_total']);u=max(ua,ub)
 assert all(x[1]<=v<x[1]+F(1,10**10) and (v*10**10).denominator==1 for x,v in ((aa,ua),(bb,ub)))
 assert F(a['upper_physical'])==ua/n and F(b['upper_physical'])==ub/n and F(a['raw_lower'])<=u
 ha=d(stage('A')/f'ROW-{i}.json');hb=d(stage('B')/f'ROW-{i}.json')
 assert A['rows'][i]['row_sha']==ha and B['rows'][i]['row_sha']==hb and a['id']==z['id']
 out.append(dict(id=z['id'],N=n,source_git=z['source_git'],source_sha=z['source_sha'],section_sha=a['section_sha'],ecp=z['ecp'],geometry_id=a['geometry_id'],S_z=str(F(a['proof']['S_z'])),active_lower=str(F(a['active_lower'])),raw_lower=str(F(a['raw_lower'])),storage_per_physical_factor=n,A_total_interval=list(map(str,aa)),B_total_interval=list(map(str,bb)),intersection_total=list(map(str,(lo,hi))),A_row_sha=ha,B_row_sha=hb,upper_physical=str(u/n),upper_total=str(u),negative=u<0))
v=dict(status='PASS',matched=9,negative_count=sum(x['negative'] for x in out),zero_count=sum(F(x['upper_total'])==0 for x in out),positive_count=sum(F(x['upper_total'])>0 for x in out),A_final_sha=af,B_final_sha=bf,rows=out)
q=T/'Molecule9-crosscomparison.json'
with q.open('xb') as f:f.write(canon(v))
print('CROSS PASS',v['matched'],'negative',v['negative_count'],'zero',v['zero_count'],'positive',v['positive_count'],d(q))
