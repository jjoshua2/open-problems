"""One cell from a trained state of another cell, all steps in order; a finished step is skipped, so a stopped run resumes.
python cell.py SOURCE.npz INSTANCE.json FOLDER [--iters 25] [--nw 2048] [--until train|check|score] ...

carry   SOURCE becomes a start for this cell (carry.py)
grow    with --grow: new numbers for the state (grow.py)
train   Newton steps with the measured curvature of the energy (train.py)
ramp    crystals: the term that drives random starts towards order (ramp.py), if the state has none; the steps below use ramped.npz then
freeze  crystals: do random starts become crystals within the burn-in of the verifier (freeze.py)?
starts  do tight clusters of electrons come apart (starts.py)?
final   params.npz and the verifier's own check of log psi
own     our own sampler (own.py)
score   the verifier's sampler, gates and statistics (score.py), once for each seed, the second one with its second sampler
twin    with --twin INSTANCE: the same crystal as the state of the cell with both spins, in FOLDER_both (both.py)
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    for k in ('source', 'instance', 'folder'):
        ap.add_argument(k)
    ap.add_argument('--iters', type=int, default=25)
    ap.add_argument('--nw', type=int, default=2048)
    ap.add_argument('--kinds', type=int, default=0)
    ap.add_argument('--liquid', action='store_true')
    ap.add_argument('--walkers', type=int, default=512, help='of the start')
    ap.add_argument('--grow', default='', help="options of grow.py, for example '--order 2 --round'")
    ap.add_argument('--train', default='', help="further options of train.py, for example '--wall 2 --quiet 2 --hold 1e-3' for a crystal with an electron between its sites")
    ap.add_argument('--burn', type=int, default=100)
    ap.add_argument('--settle', type=float, default=0.4)
    ap.add_argument('--own', type=int, default=32768, help='samples of our own sampler')
    ap.add_argument('--samples', type=int, default=65536, help="of the run with the verifier's sampler")
    ap.add_argument('--seeds', default='101')
    ap.add_argument('--until', default='score')
    ap.add_argument('--twin', default='', help='instance with both spins')
    ap.add_argument('--python', default=os.environ.get('VERIFIER_PYTHON', sys.executable), help='interpreter with the versions of jax and numpy the verifier asks for')
    a = ap.parse_args()
    a.source, a.instance, a.folder = map(os.path.abspath, (a.source, a.instance, a.folder))
    os.makedirs(a.folder, exist_ok=True)
    F = lambda name: os.path.join(a.folder, name)
    q = json.load(open(a.instance))
    n = int(q['params']['N_up']) + int(q['params']['N_dn'])
    crystal = not a.liquid and q['lattice'] in ('bcc', 'triangular', 'square')

    def step(name, *cmd, python=sys.executable):
        if os.path.exists(F(name + '.done')):
            return
        t = time.time()
        with open(F(name + '.log'), 'a') as log:
            code = subprocess.run([python, '-u', *map(str, cmd)], cwd=HERE, stdout=log, stderr=subprocess.STDOUT).returncode
        if code:
            sys.exit(f'{name} failed, see {F(name + ".log")}')
        open(F(name + '.done'), 'w').write(f'{time.time() - t:.0f} s\n')
        last = [v for v in open(F(name + '.log')).read().split('\n') if v.strip()][-1:]
        print(time.strftime('%H:%M:%S'), name, 'done in %.0f s:' % (time.time() - t), *[v[:220] for v in last], flush=True)
        if a.until == name:
            sys.exit()

    step('carry', 'carry.py', a.source, a.instance, F('start.npz'), '--walkers', a.walkers, *(['--kinds', a.kinds] if a.kinds else []), *(['--liquid'] if a.liquid else []))
    if a.grow:
        step('grow', 'grow.py', F('start.npz'), F('grown.npz'), *a.grow.split())
    step('train', 'train.py', F('grown.npz' if a.grow else 'start.npz'), F('train.npz'), '--iters', a.iters, '--nw', a.nw, '--clip', 0.2, '--burn', a.burn, '--settle', a.settle, *a.train.split())
    T = F('train.npz')
    if crystal:
        if 'p_ramp' not in np.load(T).files:
            step('ramp', 'ramp.py', T, F('ramped.npz'), *(['--share', 0.25] if q['lattice'] == 'bcc' else ['--late', 0.0725]))
            T = F('ramped.npz')
        step('freeze', 'freeze.py', T, 256, max(2000, 20 * n))
    step('starts', 'starts.py', T, 252, 5120)
    step('final', 'final.py', T, a.folder)
    step('logpsi', os.path.join(os.environ.get('VERIFIER', '/home/user/verifier_src'), 'op_verify.py'), 'logpsi-check', '--instance-file', a.instance, '--state', f'jax:{HERE}/../state.py:build', '--params', F('params.npz'), '--configs', F('cfg.npz'), python=a.python)
    step('own', 'own.py', T, a.own, F('own.json'))
    for i, seed in enumerate(a.seeds.split(',')):
        step(f'score{i + 1}', 'score.py', a.instance, F('params.npz'), seed, F(f'score{i + 1}.json'), a.samples, *(['second'] if i else []), python=a.python)
    if a.twin:
        step('twin', 'both.py', a.folder, os.path.abspath(a.twin), a.folder + '_both', a.python)
