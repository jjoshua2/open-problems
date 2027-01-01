#!/usr/bin/env python3
import json,csv,hashlib,sys,collections
from fractions import Fraction as F
from pathlib import Path
A=Path(sys.argv[1]); B=Path(sys.argv[2]); out=Path(sys.argv[3])
a=json.loads((A/'RESULT.json').read_text()); b=[json.loads(x) for x in (B/'stdout.jsonl').read_text().splitlines()]; rows=[x for x in b if x['event']=='row'];assert a['status']==b[-1]['status']=='PASS' and len(a['rows'])==len(rows)==18
assert a['claim']==b[-1]['claim']=='81cafc242b5cf53ec0272174c6f469a71171e448'
assert a['source_sha']=='c1d708f8a9312bbb21f26d711058703917ddf963d4e32f58f70880da88429b86'
assert b[-1]['source_sha']=='a5ca90460212c268f6af8e2606ecca56f9221d61e8121d4c4e27d7d2a7791385'
def overlap(i,j):return max(int(i[0]),int(j[0]))<=min(int(i[1]),int(j[1]))
out.mkdir(exist_ok=True)
res=[];n=0
for x,y in zip(a['rows'],rows):
 assert x['id']==y['id'] and x['N']==y['N'] and F(x['rs'])==F(y['rs']) and x['official_git']==y['source_git'] and F(x['lower_total'])==F(y['lower_total'])
 N=x['N'];o=a['occupations'][str(N)];v=y['proof'];p=x['components']
 assert o['up']==o['down']==y['spin_modes'] and o['K']==y['K'] and o['hist']==y['hist'] and o['momentum']==y['momentum']==[0,0]
 assert len(o['pairs'])==sum(o['hist'].values())==y['same_spin_pairs_both']==N//2*(N//2-1)
 n+=len(o['pairs'])
 assert y['spin_counts']==[N//2,N//2] and y['norm']=='1'
 assert overlap(a['ewald']['xi_ticks'],y['xi80'])
 assert overlap(p['L_ticks'],v['L80'])
 for k in ('kinetic','exchange','self'):
  assert overlap(p[k+'_ticks'],v[k+'80'])
  assert overlap(p['dilation_'+k+'_ticks'],v['dilation_components80'][k])
 assert overlap(p['total_ticks'],v['direct80']) and overlap(p['dilation_total_ticks'],v['dilation80'])
 assert overlap(p['total_ticks'],v['trial80'])
 assert list(map(int,p['presentation_total']))==list(map(int,v['ticks10']))
 U=F(x['upper_total']);L=F(x['lower_total'])
 assert U==F(v['upper_total'])==F(p['presentation_total'][1],10**10) and F(x['upper_physical'])==F(v['upper_per_electron'])==U/N
 assert U>=L
 res.append({'instance':x['id'],'N':N,'rs':x['rs'],'source_git':x['official_git'],'upper_total':str(U),'upper_physical':str(U/N),'lower_total':str(L),'lower_physical':str(L/N),'bracket_width_per_electron':str((U-L)/N),'physical_upper_decimal':format(float(U/N),'.10f')})
assert n==a['pair_logical_count']==29664
with open(out/'ROWS.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(res[0]));w.writeheader();w.writerows(res)
report={'status':'PASS','rows':len(res),'pair_logical_count':n,'modes_hist_K_momentum_source_match':True,'all_direct_and_dilation_component_overlaps':True,'same_exact_outward_1e-10_total_U':True,'A_RESULT_SHA256':hashlib.sha256((A/'RESULT.json').read_bytes()).hexdigest(),'B_RAW_SHA256':hashlib.sha256((B/'stdout.jsonl').read_bytes()).hexdigest(),'ROWS_SHA256':hashlib.sha256((out/'ROWS.csv').read_bytes()).hexdigest()}
(out/'CROSSCOMPARE.json').write_text(json.dumps(report,indent=2)+'\n')
print(report)
