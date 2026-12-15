# SPDX-License-Identifier: Apache-2.0
"""The single scalar is fixed by the training trajectories."""
import json
from pathlib import Path
import shutil
root=Path('response2')
def export():
    src=root/'real'
    dst=root/'tuned'
    dst.mkdir(exist_ok=True)
    alpha=json.loads((root/'tune.json').read_text())['scale']
    orig=(src/'state.py').read_text()
    signed=orig.replace('return sign,log-2*jax.vmap',f'return sign,log-2*{alpha!r}*jax.vmap')
    assert signed!=orig
    (dst/'state.py').write_text(signed)
    for b in [310052,685120]:
        shutil.copyfile(src/f'scaled_{b}.npz',dst/f'scaled_{b}.npz')
if __name__=='__main__':export()
