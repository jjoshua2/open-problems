"""Select actual finite noncubic strict improvements over elementary baseline."""
import json,sys
from pathlib import Path
from fractions import Fraction as Q
m={x['instance_id']:x for x in json.load(open('metadata.json'))['instances']}
allowed=set(map(int,sys.argv[1:])) if len(sys.argv)>1 else {102,178,226,64};best={};diag={}
for file in ['screen.log','refine.log']:
 if not Path(file).exists():continue
 for l in open(file):
  if not l.startswith('{'):continue
  try:d=json.loads(l)
  except:continue
  if d['N'] not in allowed:continue
  if d.get('diagnostics'):diag[d['N'],d['Nup'],d['stretch'],d['split'],tuple(d['scales'])]=d
  elif 'id' in d and (d['id'] not in best or Q(d['lower_rational'])>Q(best[d['id']]['lower_rational'])):best[d['id']]=d
rows=[];ex=[]
for id,d in sorted(best.items()):
 a=m[id];f=Q(d['lower_rational']);p=Q(d['elementary_baseline_rational']);assert a['lattice'] in ('fcc','bcc') and a['boundary']=='P' and a['params']['twist']=='Gamma' and a['n_sites']==d['N'] and a['params']['N_up']==d['Nup'] and a['params']['N_dn']==d['Ndn']
 d.update(kind='mixture' if a['lattice']=='fcc' else 'uniform',gain_over_prior_exact=str(f-p),lower_total_Ha_rational=str(f*d['N']),official_metadata_blob_sha=a['sha'],official_best_listed_VMC_Ha_per_e=min((x['energy']/d['N'] for x in a['listed'] if x['bound_type']=='variational'),default=None),finite_norm_and_tail=diag[d['N'],d['Nup'],d['stretch'],d['split'],tuple(d['scales'])])
 (rows if f>Q.from_float(d['kinetic_electrostatic_comparison_upper']) else ex).append(d)
o={'metadata_commit':json.load(open('metadata.json'))['commit'],'registry_checked_blob':json.load(open('metadata.json'))['registry_checked_blob'],'count':len(rows),'tested':len(best),'unit':'Hartree/electron','certificates':rows,'excluded':ex}
Path('registry.json').write_text(json.dumps(o,indent=2)+'\n')
lines=['# Noncubic finite compact lower bounds','', 'Comparison is the rigorous elementary Kmin−0.9/rs (not an existing registered lower or upper score).','','| ID | elementary floor | new floor | gain | morphology | λ | b |','|---|---:|---:|---:|---|---:|---:|']
for d in rows+ex:lines.append(f"| {d['id']} | {float(Q(d['elementary_baseline_rational'])):.9f} | {float(Q(d['lower_rational'])):.6f} | {float(Q(d['gain_over_prior_exact'])):.9f} | {d['kind']} | {d['split']} | {d['b']} |")
Path('TABLE.md').write_text('\n'.join(lines)+'\n');print('tested',len(best),'wins',len(rows),'excluded',len(ex))
