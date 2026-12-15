# SPDX-License-Identifier: Apache-2.0
"""Extend the wave-backflow adapter with the amplitude correction in physical x, before the new map."""
from pathlib import Path
import numpy as np
out=Path('combined/states')
out.mkdir(exist_ok=True,parents=True)
src=Path('flow/states/state.py').read_text()
line='        return base(params,jax.vmap(inverse)(x))'
assert src.count(line)==1
(out/'state.py').write_text(src.replace(line,'''        physical=jax.vmap(inverse)(x)
        sign,value=base(params,physical)
        def amp(z):
            return log_extra({"triad":params["charge_delta"]},z.reshape(26,2)/length)
        return sign,value+jax.vmap(amp)(physical)'''))
for tag,p in dict(np.load('combined/models.npz')).items():
    assert abs(p[12:]).sum()/12<.48
    for b in (310052,685120):
        w=dict(np.load(f'flow/states/full_{b}.npz'))
        w.update(charge_delta=p[:12],triad_flow=p[12:])
        np.savez(out/f'{tag}_{b}.npz',**w)
