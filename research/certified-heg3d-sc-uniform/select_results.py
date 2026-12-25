import json
from pathlib import Path
from fractions import Fraction as F
best={};p=Path('.')
for file in ['screen.log','screen_large.log','screen_refine.log']:
 for l in Path(file).read_text().splitlines():
  if not l.startswith('{'):continue
  x=json.loads(l)
  if x.get('diagnostics'):d=x;continue
  if 'id' in x and (x['id'] not in best or F(x['lower_rational'])>F(best[x['id']]['lower_rational'])):best[x['id']]=dict(x,finite_norm_and_tail=d,kind='uniform')
meta={x['instance_id']:x for x in json.loads(Path('metadata.json').read_text())['instances']};prior=json.loads(Path('prior.json').read_text());good=[];excluded=[]
for i,x in best.items():
 lo=F(x['lower_rational']);old=F(prior[i]['lower_rational']);assert old==F(x['prior_lower_rational']);assert lo<=F.from_float(x['lower_endpoint']);assert x['finite_norm_and_tail']['row_norm_upper']<1
 x['official_metadata_blob_sha']=meta[i]['sha'];x['lower_total_Ha_rational']=str(lo*x['N']);x['gain_over_prior_exact']=str(lo-old)
 (good if lo>old else excluded).append(x)
Path('registry.json').write_text(json.dumps({'tested':len(best),'count':len(good),'certificates':good,'excluded':excluded},indent=2)+'\n')
print('tested',len(best),'wins',len(good),'misses',len(excluded))
for x in good:print(x['id'],x['lower_rational'],x['gain_over_prior_exact'])
