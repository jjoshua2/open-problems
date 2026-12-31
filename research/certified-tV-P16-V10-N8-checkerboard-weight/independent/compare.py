import json,itertools
from pathlib import Path
from fractions import Fraction as F
p=Path('../tv_p16_v10_n8_charge_order_author');x=json.load(open('independent.json'));a=json.load(open(p/'result.json'))
assert x['source']==a['source_git_blob'] and x['words']==a['N8_masks'] and x['bonds']==a['bonds'] and x['plaquettes']==a['plaquettes']
assert x['BBt']==a['BBt']==[[4,0],[0,4]]
assert sorted(zip(*x['Bhop']))==sorted(zip(*a['local_q2_B'])) # local adjacent order differs
assert all(F(v)==0 for r in x['schur']for v in r) and F(a['schur_observable'])==0
assert x['histogram']==a['histogram'] and x['checkerboard']==a['checkerboards'] and x['bmin']==a['b_min'] and x['witness'][str(x['bmin'])]==a['min_witness']
# Independent direct all-row comparison via tau disagreement rather than local masks.
site=lambda x,y:(x%4)+4*(y%4)
pla=[(site(x,y),site(x+1,y),site(x+1,y+1),site(x,y+1))for x in range(4)for y in range(4)]
rows=[]
for m in range(1<<16):
 if m.bit_count()!=8:continue
 tau=[((-1)**(i%4+i//4))*(2*(m>>i&1)-1)for i in range(16)]
 B=sum(len({tau[i]for i in p})>1 for p in pla)
 D=sum((-1)**(i%4+i//4)*(m>>i&1)for i in range(16))
 rows.append((m,B,D))
auth=[tuple(map(int,l.split()))for l in open(p/'census.tsv')]
assert rows==auth and len(rows)==12870
assert [m for m,B,D in rows if B==x['bmin']]==a['min_witnesses']
print('all12870 physical census B and staggered D rows, histogram, 64 min witnesses identical')
t=x['trial'];v=a['trial'];assert t['N']==v['N'] and t['H1']==v['H1'] and F(t['U'])==F(v['U']) and t['support']==v['support']
q=dict(t['q']);y=dict(t['Hq']);H2=sum(z*z for z in y.values());assert H2==v['H2']==2432
edges={tuple(sorted((site(x,y),site(x+1,y))))for x in range(4)for y in range(4)}|{tuple(sorted((site(x,y),site(x,y+1))))for x in range(4)for y in range(4)}
reachable=set(q);vis=ext=0
for m in q:
 for i,j in edges:
  if (m>>i&1)==(m>>j&1):continue
  z=m^(1<<i)^(1<<j);reachable.add(z);vis+=1;ext+=z not in q
assert len(reachable)==v['action_rows'] and vis==v['directed_actions'] and ext==v['exterior_actions']
assert [(m,q.get(m,0),y.get(m,0))for m in sorted(reachable)]==[tuple(map(int,l.split()))for l in open(p/'trial.tsv')]
print('complete fixed trial all409 action rows,864 visits incl800 exterior, exact norm/H/H2 and U match')
for u,v in [('defectUpper','defect_upper'),('weightLower','weight_lower'),('D2Lower','D2_lower'),('normalizedD2Lower','normalized_D2_lower'),('controlWeightLower','control_weight_lower')]:assert F(x[u])==F(a[v])
assert x['primary']==a['primary']==True and x['secondary']==a['secondary']==True and a['strict']
b=(p/'checker.preflight-failed.py').read_text();c=(p/'checker.py').read_text();wrong='schur_obs=shift-10-F(BBt[0][0],4)/(shift-5-kap)';right=wrong.replace('BBt','BB')
assert b.count(wrong)==1 and b.replace(wrong,right)==c and b.index(wrong)<b.index('# Exact N8 census')
assert "NameError: name 'BBt' is not defined" in (p/'preflight-failed.log').read_text()
print('prior pre-census failure corrected single undefined-variable spelling only; no candidate/census/score existed before it')
print('all exact ratios, controls and gates agree')
