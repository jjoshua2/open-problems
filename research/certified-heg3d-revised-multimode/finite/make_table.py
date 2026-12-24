"""Build exact completed finite registry and diagnostics, separating weighted control."""
import json
from pathlib import Path
from fractions import Fraction as Q
meta=json.load(open('metadata.json'));md={r['instance_id']:r for r in meta['instances']}
pri=json.load(open('prior.json'));assert set(pri)==set(md) and len(pri)==72
results={};diag={};cases=[]
for f in ['pilot.log','screen.log','transfer.log','large.log']:
    if not Path(f).exists():continue
    for l in open(f):
        if not l.startswith('{'):continue
        try:d=json.loads(l)
        except json.JSONDecodeError:continue
        key=(d['N'],d['Nup'],d['stretch'],d['split'])
        if d.get('diagnostics'):
            diag[key]=d;continue
        d['replay_source']=f
        if key not in cases:cases.append(key)
        if d['id'] not in results or (Q(d['lower_rational']),d['lower_endpoint'])>(Q(results[d['id']]['lower_rational']),results[d['id']]['lower_endpoint']):results[d['id']]=d
# Same exact new-witness price, additional finer b grid from the controlled *unweighted* replay.
base=json.load(open('../weighted/unweighted.json'))
for d in json.load(open('../weighted/results.json'))['results']:
    k=d['id'];old=Q(base[k]['lower_rational']);fine=Q(d['unweighted_fine_floor'])
    if fine<=old:continue
    z=base[k].copy();z['b']=d['unweighted_fine_b'];z['lower_rational']=str(fine);z['lower_endpoint']=float(fine)
    z['replay_source']='../weighted/controlled.log (unweighted fine-grid control; gamma_i=1)'
    if k not in results or fine>Q(results[k]['lower_rational']):results[k]=z
accepted=[];excluded=[];untested=[]
for k,r in sorted(md.items(),key=lambda p:(p[1]['n_sites'],Q(str(p[1]['params']['rs'])))):
    assert r['model']=='HEG3D' and r['lattice']=='sc' and r['boundary']=='P' and r['params']['twist']=='Gamma'
    if k not in results:
        untested.append(k);continue
    d=results[k].copy();assert d['N']==r['n_sites'] and d['Nup']==r['params']['N_up'] and d['Ndn']==r['params']['N_dn']
    old=Q(pri[k]['lower_rational']);lo=Q(d['lower_rational'])
    d['gain_over_prior_exact']=str(lo-old);d['prior_lower_rational']=str(old)
    d['official_metadata_blob_sha']=r['sha'];d['lower_total_Ha_rational']=str(lo*d['N'])
    d['official_best_listed_VMC_Ha_per_e']=min(r['vmc'])/r['n_sites'] if r['vmc'] else None
    key=(d['N'],d['Nup'],d['stretch'],d['split'])
    dg=diag[key];assert max(dg['mode_norm_uppers'])<1 and d['scales']==dg['scales']
    d['finite_norm_and_tail']=dg
    if lo>old:accepted.append(d)
    else:excluded.append(d)
out={'metadata_commit':meta['commit'],'source_commit':'25323ffd66b9aefa717bfda79d675f2e8bcf51a5','attribution':'detochenko #350635 revised multi-mode witness, finite adaptation and exact outward replay','count':len(accepted),'tested':len(results),'unit':'Hartree/electron','certificates':accepted,'excluded_tested':excluded,'untested_official':untested}
Path('registry.json').write_text(json.dumps(out,indent=2)+'\n')
Path('cases.json').write_text(json.dumps([{'N':a,'Nup':b,'stretch':c,'split':d} for a,b,c,d in cases],indent=2)+'\n')
t=['# Attributed revised multi-mode finite 3D lower bounds','',f"{len(accepted)} strict improvements over strongest prior 72-row registry, {len(results)} rows tested, {len(untested)} untested, {len(excluded)} weaker/equal tested. Each exact floor is Ha/electron; exact stored total is in registry.json. Listed VMC remains stochastic energy reference only. The proof/witness explicitly credits detochenko #350635; finite adaptation and interval replay independent. The weighted mode test gives no extra microHa floor gains; any finer-b improvements below are unweighted control.",'','| Instance | Exact lower rational | Lower Ha/e | Prior floor | Gain | Witness split a |','|---|---:|---:|---:|---:|---:|']
for d in accepted:t.append(f"| {d['id']} | {d['lower_rational']} | {float(Q(d['lower_rational'])):.6f} | {float(Q(d['prior_lower_rational'])):.6f} | {float(Q(d['gain_over_prior_exact'])):.6f} | {d['split']} |")
t+=['','## Tested but not improved','']+[f"- {d['id']}: {d['lower_rational']} <= {d['prior_lower_rational']}" for d in excluded]
t+=['','## Untested at resource cap','']+[f"- {k}" for k in untested]
Path('TABLE.md').write_text('\n'.join(t)+'\n')
print(f"accepted {len(accepted)}, tested {len(results)}, excluded {len(excluded)}, untested {len(untested)}")
