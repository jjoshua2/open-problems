#!/bin/bash
# finish.sh CELL : gather the files of r/<folder>, the verifier's combination, the unchanged program's log psi check, package on the research branch, entry text
set -e; cd /home/claude/pm; c=$1; PY=/home/claude/vver/bin/python; V=/home/claude/ver/op_verify.py; export INST=inst$c.json; d=r/$($PY -c "import json;print(json.load(open('info.json'))['$c']['dir'])")
cp $d/score1.json sc/${c}_1.json; cp $d/score2.json sc/${c}_2.json; cp $d/score1.log sc/${c}_1.log; cp $d/score2.log sc/${c}_2.log; cp $d/params.npz sc/$c.npz; cp $d/pocket.log x$c.pocket; cp $([ -f $d/crowd_long.log ] && echo $d/crowd_long.log || echo $d/crowd.log) x$c.crowd; cp $d/train.log x$c.log; case $c in *p*) cp bx/qmbl-heg2d-pair-motion/state.py state_pm.py;; *) cp qmbl-heg2d-pair-motion/state.py state_pm.py;; esac; if [ -f $d/long1.json ]; then cp $d/score1.json sc/${c}_3.json; cp $d/score1.log sc/${c}_3.log; cp $d/long1.json sc/${c}_1.json; cp $d/long1.log sc/${c}_1.log; fi
$PY - $c $d <<'P'
import sys,json;sys.path[:0]=['/home/claude/pm','/home/claude/ver'];import op_verify
c,d=sys.argv[1:3];a,b=[json.load(open(f'sc/{c}_{k}.json')) for k in(1,2)];r=op_verify.combine(json.load(open(f'inst{c}.json')),a,b);json.dump(r,open(f'sc/{c}_comb.json','w'),indent=1);print({k:r[k] for k in('energy_per_site','sigma_per_site','agreement_sigmas','verified','problems')})
import numpy as np,glob,jax;jax.config.update('jax_enable_x64',True);from state_pm import build
f=sorted(glob.glob(f'{d}/score1.json.blocks/smp_*.npz'));x=np.load(f[len(f)//2])['x'];x=x.reshape(-1,x.shape[-1])[:16].astype(np.float64);s,l=build(json.load(open(f'inst{c}.json')))({k:v for k,v in np.load(f'sc/{c}.npz').items()},x);s,l=np.asarray(s),np.asarray(l);np.savez(f'cfg_{c}.npz',x=x,sign=s,logabs=l,logpsi=l+1j*np.pi*(s<0))
P
$PY $V logpsi-check --instance-file inst$c.json --state jax:state_pm.py:build --params sc/$c.npz --configs cfg_$c.npz > sc/$c.logpsi 2>&1 || true; tail -n 5 sc/$c.logpsi
$PY mkentry.py $c COMMIT; cd /home/claude/br; git add -A research; git -c user.name=Claude -c user.email=noreply@anthropic.com commit -qm "State on $c" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; git push -q origin HEAD:claude-heg2d-refits-20261223; H=$(git rev-parse HEAD); cd /home/claude/pm; $PY mkentry.py $c $H; echo $H
