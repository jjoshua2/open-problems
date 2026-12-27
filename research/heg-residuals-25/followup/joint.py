"""Descriptive cross-run summary for each frozen state. Run from heg-residuals-25."""
from pathlib import Path
import json
import numpy as np
from paired import pool

OUT = Path('followup/evidence')
METHODS = ('gradient_cost', 'local')


def read(prefix, seed, contrast, tilts):
    run = json.loads((OUT/f'{prefix}{seed}.json').read_text())
    assert run['seed']==seed
    both = {k:run['shifts'][contrast][k] for k in METHODS}
    run.update(shifts={'total':both},
               min_overlap=min(run['variations'][t]['overlap'] for t in tilts))
    return run


def report(runs):
    # The samples come from independent chains and different reference densities.
    # Keep the two estimators separate. Each seed contributes precisely once.
    weights = np.array([r['draws']*r['chains'] for r in runs], dtype=float)
    draws = int(weights.sum())
    weights /= draws
    methods = pool(runs,by_draws=True)['total']
    for method, summary in methods.items():
        row = [r['shifts']['total'][method] for r in runs]
        mu = np.array([v['delta'] for v in row])
        n = len(mu)
        summary['seed_se'] = np.linalg.norm(weights*(mu-summary['delta']))*np.sqrt(n/(n-1))
        summary['each_run'] = list(mu)
        summary['max_influence_rhat'] = max(v['influence']['rhat'] for v in row)
        summary['min_influence_ess_bulk'] = min(v['influence']['ess_bulk'] for v in row)
        summary['worst_half_delta'] = max(max(v['halves']) for v in row)
        summary['worst_loo_delta'] = max(v['loo'][1] for v in row)
    return dict(seeds=[r['seed'] for r in runs],draws=draws,weights=weights.tolist(),
                min_overlap=min(r['min_overlap'] for r in runs),
                max_energy_rhat=max(r['energy']['rhat'] for r in runs),
                max_logabs_rhat=max(r['logabs']['rhat'] for r in runs),**methods)


def group(runs):
    return dict(all=report(runs), **{move:report([r for r in runs if r['variant']==move])
                                    for move in ('collective','single')})


if __name__=='__main__':
    two = [read('nested-',s,'versus_parent',['primary','original']) for s in (390260,390261)]
    two += [read('',s,'candidate_minus_original',['original']) for s in (390270,390271)]
    three = [read('unlike-',s,'total',['both']) for s in (510270,510271)]
    three += [read('',s,'candidate_minus_original',['original']) for s in (510280,510281)]
    three += [read('matched-',s,'total',['full']) for s in range(510290,510294)]
    summary = dict(scope='Descriptive only, candidate minus original, microhartree per electron',
                   weighting='Proportional to draws. SE from independent chains within each seed. '
                             'seed_se is the HC1 standard error across seed means.',
                   square=group(two),radial3=group(three))
    (OUT/'joint.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
