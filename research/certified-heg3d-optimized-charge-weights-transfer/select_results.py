import json
from fractions import Fraction as Q
from pathlib import Path
prior=json.load(open('prior.json'));meta={x['instance_id']:x for x in json.load(open('metadata.json'))['instances']};num=json.load(open('numerical_candidates.json'));strong={}
for x in num:
 if x['id'] not in strong or x['gain']>strong[x['id']]['gain']:strong[x['id']]=x
best={}
for l in open('replay.log'):
 if not l.startswith('{'):continue
 x=json.loads(l)
 if x.get('diagnostics'):d=x;continue
 if 'id' not in x:continue
 assert d['split']==x['split'] and d['N']==x['N'] and d['Nup']==x['Nup'] and d['stretch']==x['stretch']
 assert Q(x['lower_rational'])<=Q.from_float(x['lower_endpoint']);assert d['row_norm_upper']<1
 best[x['id']]=dict(x,finite_norm_and_tail=d)
good=[];miss=[]
for k,x in strong.items():
 if k in best and Q(best[k]['lower_rational'])>Q(prior[k]['lower_rational']):
  y=best[k];y['official_metadata_blob_sha']=meta[k]['sha'];y['lower_total_Ha_rational']=str(Q(y['lower_rational'])*y['N']);y['gain_over_prior_exact']=str(Q(y['lower_rational'])-Q(prior[k]['lower_rational']));good.append(y)
 else:miss.append(dict(x,exact_replay=best.get(k)))
Path('registry.json').write_text(json.dumps({'count':len(good),'tested':len(strong),'certificates':good,'excluded':miss},indent=2)+'\n')
print(len(good),len(strong));forbidden=[]
for x in good:print(x['id'],x['lower_rational'],x['gain_over_prior_exact'])
