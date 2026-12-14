# SPDX-License-Identifier: Apache-2.0
"""Average neural parameters only, preserving the frozen physics checkpoint byte-exactly."""
import argparse,numpy as np
ap=argparse.ArgumentParser();ap.add_argument('--base',required=True);ap.add_argument('--out',required=True);ap.add_argument('checkpoints',nargs='+');a=ap.parse_args()
with np.load(a.base,allow_pickle=False) as b:
    p={k:b[k] for k in ('uc','ec','p')}
z=[np.load(f,allow_pickle=False) for f in a.checkpoints]
for k in ('w','bb','a'):p[k]=np.mean([v[k] for v in z],axis=0)
np.savez_compressed(a.out,**p)
