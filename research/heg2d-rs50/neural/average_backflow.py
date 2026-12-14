# SPDX-License-Identifier: Apache-2.0
import argparse,numpy as np
ap=argparse.ArgumentParser();ap.add_argument('--base',default='refine_frozen.npz');ap.add_argument('--out',required=True);ap.add_argument('states',nargs='+');a=ap.parse_args()
with np.load(a.base,allow_pickle=False) as z:p={k:z[k] for k in ('uc','ec','p','w','bb','a')}
p['bc']=np.mean([np.load(s,allow_pickle=False)['bc'] for s in a.states],axis=0);np.savez_compressed(a.out,**p)
