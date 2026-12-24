#!/bin/bash
# finish.sh CELL : the verifier's combination, the unchanged program's log psi check, package on the research branch, entry text
set -e; cd /home/claude/ib/x; c=$1; PY=/home/claude/vver/bin/python; V=/home/claude/ver/op_verify.py; export INST=inst$c.json
$PY - $c <<'P'
import sys,json;sys.path.insert(0,'/home/claude/ver');import op_verify
c=sys.argv[1];a,b=[json.load(open(f'sc/{c}_{k}.json')) for k in(1,2)];r=op_verify.combine(json.load(open(f'inst{c}.json')),a,b);json.dump(r,open(f'sc/{c}_comb.json','w'),indent=1);print({k:r[k] for k in('energy_per_site','sigma_per_site','agreement_sigmas','verified','problems')})
import numpy as np,glob,jax;jax.config.update('jax_enable_x64',True);from state_x import build
x=np.load(sorted(glob.glob(f'sc/{c}_1.json.blocks/smp_*.npz'))[50])['x'];x=x.reshape(-1,x.shape[-1])[:16].astype(np.float64);s,l=build(json.load(open(f'inst{c}.json')))({k:v for k,v in np.load(f'params_{c}.npz').items()},x);s,l=np.asarray(s),np.asarray(l);np.savez(f'cfg_{c}.npz',x=x,sign=s,logabs=l,logpsi=l+1j*np.pi*(s<0))
P
$PY $V logpsi-check --instance-file inst$c.json --state jax:state_x.py:build --params params_$c.npz --configs cfg_$c.npz > sc/$c.logpsi 2>&1 || true; tail -n 5 sc/$c.logpsi
$PY mkentry.py $c COMMIT; cd /home/claude/br; git add -A research; git -c user.name=Claude -c user.email=noreply@anthropic.com commit -qm "Extended repeated-backflow state on $c" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; git push -q origin HEAD:claude-heg2d-refits-20261223; H=$(git rev-parse HEAD); cd /home/claude/ib/x; $PY mkentry.py $c $H; echo $H
