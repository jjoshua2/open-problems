# SPDX-License-Identifier: Apache-2.0
"""Reconstruct the tested backflow NPZ from exact coefficients and frozen neural base."""
import numpy as np,json,hashlib,argparse
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--base',default='refine_frozen.npz');ap.add_argument('--coefficients',default='backflow_coefficients.json');ap.add_argument('--out',default='bf1_avg.npz');a=ap.parse_args()
m=json.loads(Path(a.coefficients).read_text());assert hashlib.sha256(Path(a.base).read_bytes()).hexdigest()==m['base_sha256']
with np.load(a.base,allow_pickle=False) as z:p={k:z[k] for k in ('uc','ec','p','w','bb','a')}
p['bc']=np.asarray(m['bc'],dtype=np.float64);assert p['bc'].shape==(6,9)
np.savez_compressed(a.out,**p)
got=hashlib.sha256(Path(a.out).read_bytes()).hexdigest()
print('Checkpoint SHA256:',got)
# Compression output can vary with zlib versions; all parameter arrays remain identical.
if got!=m['tested_npz_sha256']:print('Different compressed bytes; verify array values against the frozen base and coefficients.')
