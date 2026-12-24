import sys,json;sys.path.insert(0,'/home/claude/quantum-many-body-leaderboard/verifier');import op_verify
t,rs=sys.argv[1:3];a,b=[json.load(open(f'sc/{t}_{k}.json')) for k in (1,2)];r=op_verify.combine(json.load(open(f'inst{rs}.json')),a,b);json.dump(r,open(f'sc/{t}_comb.json','w'),indent=1)
for c in (a,b): print(c['energy_per_site'],c['sigma_per_site'],c['status'],c['qualified'],[g['name'] for g in c['physics_gates']+c['gates'] if g.get('status',g.get('pass')) not in ('pass',True)],c['local_energy_note'][-60:],[g['detail'][:60] for g in c['gates'] if g['name'] in('rhat','tails')])
print({k:r[k] for k in ('energy_per_site','sigma_per_site','agreement_sigmas','verified','problems','below_estimates','target')})
