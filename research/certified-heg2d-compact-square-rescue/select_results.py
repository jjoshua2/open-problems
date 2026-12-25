import json
from pathlib import Path
from fractions import Fraction as Q
pr=json.load(open('prior.json'));m={x['instance_id']:x for x in json.load(open('metadata.json'))['instances']}
import sys
allowed=set(map(int,sys.argv[1:])) if len(sys.argv)>1 else set((57,113))
baseline={d['id']:Q(d['matched_gaussian_lower_rational']) for d in json.load(open('predecessor_excluded.json'))}
best={};diags={}
for file,mode in [('screen.log','old'),('refine.log','old')]:
 if not Path(file).exists():continue
 for l in open(file):
  if not l.startswith('{'):continue
  try:d=json.loads(l)
  except:continue
  if d.get('N') not in allowed:continue
  k=d.get('kernel','compact') if mode=='old' else 'multimode'
  if d.get('diagnostics'):
   key=(d['N'],d['stretch'],d['split'],k,tuple(d.get('scales',[d.get('scale')])))
   diags[key]=d
  elif 'id' in d:
   key=(d['id'],k)
   if key not in best or d['lower_endpoint']>best[key]['lower_endpoint']:best[key]=d
rows=[];ex=[];controls=[]
for (id,k),d in sorted(best.items()):
 p=Q(pr[id]['lower_rational']);f=Q(d['lower_rational']);a=m[id]
 assert a['params']['twist']=='Gamma' and a['params']['N_up']==d['Nup'] and a['params']['N_dn']==d['Ndn'] and (d['Ndn']==0 or d['Nup']==d['Ndn']) and a['lattice']=='square' and a['boundary']=='P' and d['N'] in (57,113) and d['Nup']==d['N'] and d['Ndn']==0
 d.update(kernel=k,gain_over_prior_exact=str(f-p),lower_total_Ha_rational=str(f*d['N']),official_metadata_blob_sha=a['sha'],official_best_listed_VMC_Ha_per_e=min(a['vmc'])/d['N'] if a.get('vmc') else None,finite_norm_and_tail=diags[d['N'],d['stretch'],d['split'],k,tuple(d.get('scales',[d.get('scale')]))])
 if k=='compact':
  gf=max(baseline[id],Q(best[(id,'gaussian')]['lower_rational']))
  d.update(matched_gaussian_lower_rational=str(gf),gain_over_matched_gaussian_exact=str(f-gf))
  (rows if f>p and f>gf else ex).append(d)
 else:controls.append(d)
res={'metadata_commit':'8f93cdc52874c5da118c520485f6ce9b5d2eda16','unit':'Hartree/electron','count':len(rows),'tested':len(rows)+len(ex),'certificates':rows,'excluded':ex,'matched_controls':controls}
Path('registry.json').write_text(json.dumps(res,indent=2)+'\n')
lines=['# Actual 2D finite compact kernel result','','Old dimension-specific radial witness with compact projected kernel vs strongest prior exact Gaussian/shell floor.','','| ID | prior | new | gain | stretch | λ | b |','|---|---:|---:|---:|---:|---:|---:|']
for d in rows+ex:lines.append(f"| {d['id']} | {float(Q(d['prior_lower_rational'])):.6f} | {float(Q(d['lower_rational'])):.6f} | {float(Q(d['gain_over_prior_exact'])):.6f} | {d['stretch']} | {d['split']} | {d['b']} |")
Path('TABLE.md').write_text('\n'.join(lines)+'\n')
print('compact tested',len(rows)+len(ex),'wins',len(rows),'exclusions',len(ex),'controls',len(controls))
