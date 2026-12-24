import json,sys
from fractions import Fraction as Q
from pathlib import Path
meta=json.load(open('metadata.json'));pr=json.load(open('prior.json'));m={x['instance_id']:x for x in meta['instances']}
best={};diag={}
for file in sys.argv[1:] or ['screen.log','refine.log']:
 if not Path(file).exists():continue
 for l in open(file):
  if not l.startswith('{'):continue
  try:d=json.loads(l)
  except json.JSONDecodeError:continue
  if d.get('diagnostics'):diag[(d['N'],d['split'],d['stretch'],tuple(d['scales']))]=d
  elif 'id' in d and (d['id'] not in best or d['lower_endpoint']>best[d['id']]['lower_endpoint']):best[d['id']]=d
rows=[];ex=[]
for k,d in sorted(best.items(),key=lambda x:(x[1]['N'],Q(x[1]['rs']))):
 p=Q(pr[k]['lower_rational']);f=Q(d['lower_rational']);a=m[k];assert a['params']['twist']=='Gamma' and a['params']['N_up']==d['Nup'] and a['params']['N_dn']==d['Ndn'] and d['Nup']==d['N'] and d['Ndn']==0 and a['lattice']=='sc' and a['boundary']=='P'
 d.update(gain_over_prior_exact=str(f-p),lower_total_Ha_rational=str(f*d['N']),official_metadata_blob_sha=a['sha'],official_best_listed_VMC_Ha_per_e=min(a['vmc'])/d['N'] if a.get('vmc') else None,finite_norm_and_tail=diag[d['N'],d['split'],d['stretch'],tuple(d['scales'])])
 (rows if f>p else ex).append(d)
out={'metadata_commit':meta['commit'],'prior_registry_revisions':['lts_ueg_new_overlap/finite/registry.json','lts_ueg_n246/frozen/registry.json'],'source_commit':'25323ffd66b9aefa717bfda79d675f2e8bcf51a5','attribution':'detochenko #350635 multimode theorem and radial witness, jjoshua2 #352629 positive ball-mixture finite transfer','count':len(rows),'tested':len(best),'unit':'Hartree/electron','certificates':rows,'excluded':ex}
Path('registry.json').write_text(json.dumps(out,indent=2)+'\n')
lines=['# Finite positive solid-ball mixture lower-bound results','','These are finite deterministic lower bounds, not upper scores. Prior is the strongest frozen Gaussian multimode/earlier ledger floor.','','| QMBL ID | prior floor | improved floor | gain (Ha/e) | charge scale λ | b |','|---|---:|---:|---:|---:|---:|']
for d in rows:lines.append(f"| {d['id']} | {float(Q(d['prior_lower_rational'])):.6f} | {float(Q(d['lower_rational'])):.6f} | {float(Q(d['gain_over_prior_exact'])):.6f} | {d['split']} | {d['b']} |")
lines+=['','## Excluded (no improvement over prior)','']+[f"- {d['id']}: best candidate {float(Q(d['lower_rational'])):.6f}, prior {float(Q(d['prior_lower_rational'])):.6f}" for d in ex]
Path('TABLE.md').write_text('\n'.join(lines)+'\n');print('tested',len(best),'wins',len(rows),'excluded',len(ex))
