"""Select exact completed N246 finite floor gains from shared-grid run."""
import json
from pathlib import Path
from fractions import Fraction as Q
meta=json.load(open('metadata.json'));md={r['instance_id']:r for r in meta['instances'] if r['n_sites']==246}
assert len(md)==4
pri=json.load(open('prior.json'));old={'1':'5901/12500','5':'-2323/20000','10':'-3677/50000','20':'-4113/100000'}
best={};diag={}
for l in open('n246.log'):
 if not l.startswith('{'):continue
 try:d=json.loads(l)
 except json.JSONDecodeError:continue
 if d.get('diagnostics'):diag[d['split']]=d;continue
 if d['id'] not in best or (Q(d['lower_rational']),d['lower_endpoint'])>(Q(best[d['id']]['lower_rational']),best[d['id']]['lower_endpoint']):best[d['id']]=d
rows=[];excluded=[];untested=[]
for k,r in sorted(md.items(),key=lambda x:Q(str(x[1]['params']['rs']))):
 assert r['model']=='HEG3D' and r['lattice']=='sc' and r['boundary']=='P' and r['params']['twist']=='Gamma' and r['params']['N_up']==r['params']['N_dn']==123
 assert Q(pri[k]['lower_rational'])==Q(old[str(r['params']['rs'])])
 if k not in best:untested.append(k);continue
 d=best[k].copy();floor=Q(d['lower_rational']);p=Q(pri[k]['lower_rational']);d['gain_over_prior_exact']=str(floor-p);d['lower_total_Ha_rational']=str(floor*246);d['official_metadata_blob_sha']=r['sha'];d['official_best_listed_VMC_Ha_per_e']=min(r['vmc'])/246 if r['vmc'] else None;d['finite_norm_and_tail']=diag[d['split']]
 assert max(diag[d['split']]['mode_norm_uppers'])<1
 assert d['scales']==diag[d['split']]['scales']
 if floor>p:rows.append(d)
 else:excluded.append(d)
out={'metadata_commit':meta['commit'],'registry_prior_commit':'354616b1f518b75fcb74be91ced251b8e055f3c4','source_commit':'25323ffd66b9aefa717bfda79d675f2e8bcf51a5','attribution':'detochenko #350635 revised multi-mode witness; independently enclosed finite N246 transfer','count':len(rows),'tested':len(best),'unit':'Hartree/electron','certificates':rows,'excluded_tested':excluded,'untested_official':untested}
Path('registry.json').write_text(json.dumps(out,indent=2)+'\n')
t=['# N246 finite revised multi-mode lower bounds','',f'{len(rows)} strict improvements, {len(excluded)} weaker/equal, {len(untested)} untested. Exact total rational in registry.json.','', '| Instance | Exact lower rational | Lower Ha/e | Prior floor | Gain | Split a | b |','|---|---:|---:|---:|---:|---:|---:|']
for d in rows:t.append(f"| {d['id']} | {d['lower_rational']} | {float(Q(d['lower_rational'])):.6f} | {float(Q(d['prior_lower_rational'])):.6f} | {float(Q(d['gain_over_prior_exact'])):.6f} | {d['split']} | {d['b']} |")
for d in excluded:t.append(f"Excluded {d['id']}: {d['lower_rational']} <= {d['prior_lower_rational']}")
for k in untested:t.append(f"Untested: {k}")
Path('TABLE.md').write_text('\n'.join(t)+'\n')
print(len(rows),'improvements',len(excluded),'exclusions',len(untested),'untested')
