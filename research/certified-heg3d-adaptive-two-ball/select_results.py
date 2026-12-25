import json
from pathlib import Path
from fractions import Fraction as F
best={};uniform={}
for file in ['screen.log','refine.log','moderate.log']:
 for l in Path(file).read_text().splitlines():
  if not l.startswith('{'):continue
  x=json.loads(l)
  if x.get('diagnostics'):d=x;continue
  if 'id' not in x:continue
  assert d['N']==x['N'] and d['Nup']==x['Nup'] and d['split']==x['split'] and d['stretch']==x['stretch']
  y=dict(x,finite_norm_and_tail=d,kind='two-ball')
  if F(x['split'].split(':')[1])==0:
   if x['id'] not in uniform or F(x['lower_rational'])>F(uniform[x['id']]['lower_rational']):uniform[x['id']]=y
  if x['id'] not in best or F(x['lower_rational'])>F(best[x['id']]['lower_rational']):best[x['id']]=y
meta={x['instance_id']:x for x in json.loads(Path('metadata.json').read_text())['instances']};prior=json.loads(Path('prior.json').read_text());good=[];excluded=[]
for i,x in best.items():
 lo=F(x['lower_rational']);old=F(prior[i]['lower_rational']);assert old==F(x['prior_lower_rational']);assert lo<=F.from_float(x['lower_endpoint']);assert x['finite_norm_and_tail']['row_norm_upper']<1
 x['official_metadata_blob_sha']=meta[i]['sha'];x['lower_total_Ha_rational']=str(lo*x['N']);x['gain_over_prior_exact']=str(lo-old);x['uniform_control']=uniform[i]['lower_rational'];x['gain_over_matched_uniform']=str(lo-F(x['uniform_control']))
 (good if lo>old else excluded).append(x)
Path('registry.json').write_text(json.dumps({'tested':len(best),'count':len(good),'certificates':good,'excluded':excluded},indent=2)+'\n')
print('tested',len(best),'wins',len(good),'misses',len(excluded))
for x in good:print(x['id'],x['split'],x['lower_rational'],x['gain_over_prior_exact'],x['gain_over_matched_uniform'])
