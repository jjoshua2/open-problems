#!/bin/bash
# lpcheck.sh TAG RS : official program loads the exported state and compares it on 16 sampled configurations
cd /home/claude/n09/m; T=$1
/home/claude/vver/bin/python - $T <<'P'
import sys,numpy as np
t=sys.argv[1];d=np.load(f'sc/{t}_1.json.blocks/smp_00100.npz');x=d['x'];print({k:d[k].shape for k in d.files});x=x.reshape(-1,x.shape[-1])[:16];x=x.astype(np.float64)
import json,jax;jax.config.update('jax_enable_x64',True)
import os;build=__import__('state_x' if os.environ.get('EXT') else 'state').build
p={k:v for k,v in np.load(f'params_{t}.npz').items()};inst=json.load(open(f'inst{t[1:]}.json'));f=build(inst)
s_,l_=f(p,x);sg=np.asarray(s_);la=np.asarray(l_)
np.savez(f'cfg_{t}.npz',x=x,sign=sg,logabs=la,logpsi=la+1j*np.pi*(sg<0))
P
/home/claude/vver/bin/python /home/claude/quantum-many-body-leaderboard/verifier/op_verify.py logpsi-check --instance-file inst$2.json --state jax:state${EXT:+_x}.py:build --params params_$T.npz --configs cfg_$T.npz 2>&1 | tee sc/$T.logpsi
