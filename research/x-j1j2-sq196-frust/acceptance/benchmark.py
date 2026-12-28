"""Equal-work comparisons. Timings are CPU seconds from the driver."""
import json
import numpy as np
from report import row


def timing(mix):
    rows=[row(f'out/panel-{seed}-{mix}.npz') for seed in (22,33,44)]
    cpu=np.mean([r['run']['cpu'] for r in rows])
    def cost(key):
        return cpu*np.mean([(r['all']['chain_se'] if key=='chain' else r['sigma'])**2 for r in rows])
    # CPU for the equal-weight mean times its estimated variance, ignoring seed correlations.
    return dict(cpu=cpu,cost=cost('conservative'),chain_cost=cost('chain'),
                seeds=[r['run']['seed'] for r in rows],energies=[r['all']['energy'] for r in rows],
                sigma=[r['sigma'] for r in rows],max_repeat=max(r['max_identical'] for r in rows),
                acceptance=np.mean([r['moves'] for r in rows]))


def replay():
    slow,fast=[np.load(f'out/{k}.npz') for k in ('reference-33','panel-33-.05')]
    return dict(spins_changed=int(np.any(slow['xs']!=fast['xs'],axis=2).sum()),
                max_energy_difference_per_site=float(abs(slow['o'][...,4]-fast['o'][...,4]).max()/196),
                slow_cpu=json.loads(str(slow['info']))['cpu'],fast_cpu=json.loads(str(fast['info']))['cpu'])


if __name__=='__main__':
    out={k:timing(k) for k in ('0','.05','1')}
    out['mixed_relative_to_direct']={k:out['.05'][k]/out['1'][k] for k in ('cpu','cost','chain_cost')}
    out['reference']=replay()
    print(json.dumps(out,indent=2))
