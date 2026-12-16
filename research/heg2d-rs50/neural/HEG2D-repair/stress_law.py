# SPDX-License-Identifier: Apache-2.0
"""Check the complete preimage density on 4 probes per test and development cell."""
from report import old,dev,save,held,terms,np
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory
# Historical module loads its own locked.json at import.
with chdir(old):
    from cluster import probe

if __name__=='__main__':
    d={}
    for k in dev+held:
        if k in held:z=probe(k,terms(k))
        else:
            with TemporaryDirectory() as root:
                for folder in ('archive','models'):
                    (Path(root)/folder).symlink_to((old/folder).resolve())
                (Path(root)/'radial.so').symlink_to(Path('radial.so').resolve())
                with chdir(root):z=probe(k,terms(k))
        d[k]={name:np.max(z[name]['log_volume_adjusted'][1:]) for name in terms(k)}
        print(k,d[k]['reciprocal'],d[k]['spin'])
    save('compression.json',d)
