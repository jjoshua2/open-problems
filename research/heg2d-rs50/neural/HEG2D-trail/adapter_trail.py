# SPDX-License-Identifier: Apache-2.0
"""Export short and long repeated fields in the same format as HEG2D-order."""
import json,shutil
from pathlib import Path
import numpy as np
import sys
root = Path('path')
ref = json.loads(Path('coupled/compressed.json').read_text())
frozen = json.loads((root/'frozen.json').read_text())
variants = dict(full6=(1.2,6,1.2,1.2),full5=(1.,5,1.,1.),reduced3=(.6,3,.4,.6),reduced5=(1.,5,2/3,1.),
                two=(.4,4,*frozen['t4n4']['two'][:2]))

def export(name):
    t,n,pa,qa = variants[name]
    source = Path('order/linear')
    dest = root/name
    dest.mkdir(exist_ok=True)
    start,rest = (source/'state.py').read_text().split('# New two-step layer in fractional coordinates.')
    end = rest[rest.index('def angular('):]
    p = np.array(ref['p'])*t
    pair = np.array(ref['pars']['motion']['a'][:6])*pa
    c = ref['pars']['motion']['weight']*qa/t**2
    header = f"""# Repeat the compact field with separate pair and squared-field rates.
MOTION={(p[:6]/n).tolist()}
STEPS={n}
PAIR={pair.tolist()}
SQUARED={c}

"""
    (dest/'state.py').write_text(start+header+end)
    for f in source.glob('scaled_*.npz'): shutil.copyfile(f,dest/f.name)
    i,j = np.triu_indices(6)
    a = np.r_[pair,c*p[i]*p[j]*np.where(i==j,1.,2.)]
    return dict(p=p.tolist(),n=n,params=dict(compact=a.tolist()))

if __name__=='__main__':
    import verify_order
    # Reuse the independent, unfused angular-gradient and JAX tests.
    for tag in sys.argv[1:] or variants:
        info = export(tag)
        verify_order.here = root/tag
        (verify_order.here/'next.json').write_text(json.dumps(info,indent=2))
        # The older verification script expects the adapter in its layer subdirectory.
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/'layer').symlink_to(verify_order.here.resolve(),target_is_directory=True)
            shutil.copyfile(verify_order.here/'next.json',folder/'next.json')
            verify_order.here = folder
            verify_order.verify('layer')
