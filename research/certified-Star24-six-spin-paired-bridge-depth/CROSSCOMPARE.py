#!/usr/bin/env python3
"""Read-only comparison of independently reviewed actual Star24 target records."""
import json,csv,io,pathlib,hashlib
from fractions import Fraction as F
T=pathlib.Path('/tmp');TAG='Star24-six-spin-paired-bridge-depth'
def H(b):return hashlib.sha256(b).hexdigest()
def G(b):return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def j(p):return json.loads(p.read_bytes())
def canonical(o):return (json.dumps(o,sort_keys=True,separators=(',',':'))+'\n').encode()
C=T/(TAG+'-common-source-20270102')
A,B=[T/(TAG+'-Lane'+l+'-actual-20270102')for l in 'AB']
rows=[j(p/'TARGET.json')for p in [A,B]]
a,b=rows
assert {k:v for k,v in a.items()if k not in ('lane','proof')}=={k:v for k,v in b.items()if k not in ('lane','proof')}
assert a['lane']=='A' and b['lane']=='B' and a['status']==b['status']=='PASS'
source=C/'SOURCE-main.json'
assert source.read_bytes()==(C/'SOURCE-pin.json').read_bytes()==(C/'SOURCE-old.json').read_bytes() and G(source.read_bytes())==a['source_git'] and H(source.read_bytes())==a['source_sha']
lower=F(a['lower_physical']);upper=F(a['upper_physical']);old=F(a['prior_lower']);oldup=F(a['prior_upper']);floor=F(a['class_floor']);Tmax=F(a['gibbs_kBT_over_J'])
assert 4*a['N']==a['factor']==96 and all(F(a[k])==96*F(a[v])for k,v in [('lower_raw','lower_physical'),('upper_raw','upper_physical'),('prior_raw_lower','prior_lower'),('prior_raw_upper','prior_upper')])
assert old<lower<=upper<oldup==floor and a['depth_min']==3 and Tmax==F(10,7)*(floor-upper)
lo=[r for r in csv.DictReader(io.StringIO((C/'CURRENT-LOWER.csv').read_text())) if r['instance']==a['id']];assert len(lo)==1 and F(lo[0]['physical_lower_exact'])==old and F(lo[0]['storage_total_lower_exact'])==96*old and int(lo[0]['storage_per_physical_factor'])==96
up=[l for l in (C/'CURRENT-UPPER.md').read_text().splitlines()if l.startswith('| '+a['id']+' |')];assert len(up)==1 and F(up[0].split('|')[2].strip())==oldup and F(up[0].split('|')[3].strip())==96*oldup
ap,bp=a['proof'],b['proof'];d=[1,6,15,20,15,6,1];sectors=[]
for i,(x,y) in enumerate(zip(ap['sectors'],bp['sectors'])):
 assert x['popcount']==y['popcount']==i and x['masks']==y['masks'] and len(x['masks'])==d[i] and x['K']==y['K'] and len(x['K'])==d[i]
 assert x['positive']['shift']==y['positive']['shift']==122111026 and x['positive']['status']=='POSITIVE' and y['positive']['status']=='PASS'
 assert x['neighbor']['shift']==y['neighbor']['shift']==122111025 and (x['neighbor']['status']=='NONPOSITIVE')==(y['neighbor']['status']=='NONPSD')==(i==3)
 assert all(F(v)>0 for v in x['positive']['pivots']+y['positive']['pivots'])
 sectors.append(dict(popcount=i,dimension=d[i],matrix_sha=H(canonical(x['K'])),neighbor_positive=i!=3))
assert len(sectors)==7 and sum(d)==64
four=[]
for x,y in zip(ap['four_spin'],bp['four_spin']):
 assert x['case']==y['case'] and sorted(x['edges'])==sorted(y['edges'])
 assert all(x[k]==y[k]for k in ('K','p','v','norm2','numerator','energy'))
 assert x['zero_means']=={k:[0]*4 for k in ('x','y_imag','z')} and y['zero_means']==[[0]*3 for _ in range(4)]
 four.append(dict(case=x['case'],matrix_sha=H(canonical(x['K'])),vector_sha=H(canonical(x['v'])),norm2=x['norm2'],numerator=x['numerator'],energy=x['energy']))
assert len(four)==2
at,bt=ap['topology'],bp['topology'];assert at['triangles']==bt['triangles']==8 and at['bridges']==bt['bridges']==12 and at['triangle_bonds']==bt['triangle_edges']==24
assert at['bridge_cover_weight']==bt['bridge_weight_each']=='1/2' and at['pair_min']==bp['pairing']['min_pairs']==4 and at['component_max']==bp['pairing']['Cmax']==4 and at['gain_per_pair']==bp['pairing']['saving']=='15/134'
assert not at['connectedness_assumed'] and not at['actual_graph_reconstructed'] and not bp['pairing']['connectedness_claim'] and not bp['coordinate_graph_claim']
assert F(ap['class_thermal']['class_floor'])==F(bp['depth']['class_floor'])==floor and F(ap['class_thermal']['gibbs_kBT_over_J'])==F(bp['depth']['fixed_temperature'])==Tmax and ap['class_thermal']['pure_and_mixed'] and bp['depth']['mixed_convex_scope']
native=[]
for l,p in zip('AB',[A,B]):
 n=T/(TAG+'-Lane'+l+'-native-20270102');r=j(n/'NATIVE.json')
 assert r['status']=='PASS' and r['native_exit']==0 and r['guard_stop']is None and r['remaining_processes']==[] and r['samples']>0
 assert H((p/'AUTH.json').read_bytes())==r['auth_sha'] and H((p/'PRELOCK.sha256').read_bytes())==r['prelock_sha']
 native.append(dict(lane=l,target_sha=H((p/'TARGET.json').read_bytes()),generic_sha=H((p/'GENERIC.json').read_bytes()),native_sha=H((n/'NATIVE.json').read_bytes()),cpu_s=r['native_cpu_s'],samples=r['samples'],HWM=r['aggregate_hwm_bound_bytes']))
out=dict(status='PASS',shared={k:v for k,v in a.items()if k not in ('lane','proof')},sectors=sectors,four_spin=four,topology=dict(triangles=8,bridges=12,component_max=4,pair_min=4,saving='15/134',connectedness_assumed=False),bounds=dict(old_width=str(oldup-old),new_width=str(upper-lower),lower_gain=str(lower-old),upper_gain=str(oldup-upper),fraction_width_reduction=str(1-(upper-lower)/(oldup-old))),native=native)
print(canonical(out).decode(),end='')
