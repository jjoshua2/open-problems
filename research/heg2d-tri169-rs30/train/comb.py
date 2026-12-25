"""python comb.py FIRST.json SECOND.json INSTANCE.json OUT.json : two full runs combined by the verifier's own rule"""

import os, sys, json

sys.path.insert(0, os.environ.get('VERIFIER', '/home/user/verifier_src'))
import op_verify

a, b, inst = [json.load(open(f)) for f in sys.argv[1:4]]
r = op_verify.combine(inst, a, b)
json.dump(r, open(sys.argv[4], 'w'), indent=1)
for c in (a, b):
    print(
        c['energy_per_site'],
        c['sigma_per_site'],
        c['status'],
        c['qualified'],
        [g['name'] for g in c['physics_gates'] + c['gates'] if g.get('status', g.get('pass')) not in ('pass', True)],
        c['local_energy_note'][-60:],
        [g['detail'][:60] for g in c['gates'] if g['name'] in ('rhat', 'tails')],
    )
print({k: r[k] for k in ('energy_per_site', 'sigma_per_site', 'agreement_sigmas', 'verified', 'problems', 'below_estimates', 'target')})
