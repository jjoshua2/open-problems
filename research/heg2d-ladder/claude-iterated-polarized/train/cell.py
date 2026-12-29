"""One cell from a trained state of another cell, all steps in order; a step that is done is skipped, so a stopped run resumes.
python cell.py N N_UP RS SOURCE.npz FOLDER INSTANCE.json [--iters 80] [--until train|starts|score] [--pair none] [--crystal SITES]

carry   SOURCE (a training file or params.npz of any size and density) becomes a start for this cell
crystal with --crystal: plane waves are replaced by orbitals around the sites of a crystal (crystal.py)
sr      a few steps of stochastic reconfiguration (vmc.py), 2,048 walkers
train   Newton steps with the measured curvature of the energy (newton.py), 4,096 walkers; only these remove wrong total spins at low density
starts  uniform random starts and tight clusters: does any electron stay trapped?
score   the verifier's own sampler, gates and statistics at full length, once per seed (the second one with its second sampler), then combined
own     our own sampler from random starts, 65,536 samples: a check of the full runs"""

import argparse, json, os, shutil, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
for a, t in (('n', int), ('nup', int), ('rs', float), ('source', str), ('folder', str), ('instance', str)):
    ap.add_argument(a, type=t)
ap.add_argument('--iters', type=int, default=80, help='Newton steps')
ap.add_argument('--sr', type=int, default=15, help='steps of stochastic reconfiguration before them')
ap.add_argument('--nw', type=int, default=4096, help='walkers of the Newton steps')
ap.add_argument('--until', default='score')
ap.add_argument('--pair', default='f0,f2,e0,e2', help='radial functions of the pair-motion term; none leaves a state of iterated backflow alone')
ap.add_argument('--lifts', type=int, default=0, help='classes of pair lifts to add if the source has none')
ap.add_argument('--law', type=int, default=0, help='1: all lifts by a law of 12 numbers, next to the list; for 58 electrons and more')
ap.add_argument('--crystal', type=int, default=0, help='sites of a crystal: electrons near the sites of the lowest crystal of the cell instead of a liquid')
ap.add_argument('--seeds', default='101,202')
ap.add_argument('--own', type=int, default=65536, help='samples of our own sampler; 0 leaves that step for a later call')
ap.add_argument('--sizes', default='65536,131072,262144,524288', help='samples of a full run; the next one is taken only if the R-hat gate fails')
ap.add_argument(
    '--python',
    default=os.environ.get('VERIFIER_PYTHON', sys.executable),
    help='interpreter of the full runs: one with the versions of jax and numpy the verifier asks for',
)
a = ap.parse_args()
os.makedirs(a.folder, exist_ok=True)
F = lambda name: os.path.join(os.path.abspath(a.folder), name)
env = {**os.environ, 'INST': os.path.abspath(a.instance)}


def step(name, done, *cmd, python=sys.executable, **extra):
    if os.path.exists(F(done)):
        return
    t = time.time()
    with open(F(name + '.log'), 'a') as log:
        code = subprocess.run([python, '-u', *cmd], cwd=HERE, env={**env, **extra}, stdout=log, stderr=subprocess.STDOUT).returncode
    if code:
        sys.exit(f'{name} failed, see {F(name + ".log")}')
    open(F(name + '.done'), 'w').write(f'{time.time() - t:.0f} s\n')
    print(name, 'done in %.0f s' % (time.time() - t), flush=True)


lib, src = os.path.join(HERE, 'libpsi.so'), os.path.join(HERE, 'psi.cpp')
if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):  # compiled log|psi| for the sampler of the full runs
    subprocess.run(['g++', '-O3', '-march=native', '-ffast-math', '-shared', '-fPIC', '-pthread', src, '-o', lib], check=True)
rs = f'{a.rs:g}'
cfg = '{"layers":3,"K":10,"npw":6,"rs":%s,"nup":%d,"ndn":%d}' % (rs, a.nup, a.n - a.nup)
step('carry', 'carry.done', 'carry.py', os.path.abspath(a.source), F('start.npz'), str(a.n), str(a.nup), rs, NDEV='1', LAW=str(a.law))
if a.crystal:
    step('crystal', 'crystal.done', 'crystal.py', F('start.npz'), F('start.npz'), '--sites', str(a.crystal))
walk = 2.2 * (26 / a.n) ** 0.89
burn = '400' if 'jittered' in open(F('carry.log')).read() else '100'
sr = '--useavg 0 --ema .9 --nw 2048 --floor .2 --tmax 1e9 --dtau .5 --decay 60 --mu .9 --lam 2e-2 --lam0 .1 --clip .2'.split()
pair = [] if a.pair == 'none' or a.nup == a.n else ['--pair', a.pair]  # the term belongs to opposite spins
s = np.load(F('start.npz'))
if pair and ('p_cl' in s or a.lifts):  # the lifts of the source, or new ones
    pair += ['--lifts', str(s['p_cl'].size if 'p_cl' in s else a.lifts)]
if pair and 'p_cq' in s:
    pair += ['--law', '1']
step(
    'sr',
    'sr.done',
    'vmc.py',
    F('sr'),
    '--cfg',
    cfg,
    '--init',
    F('start.npz'),
    *pair,
    *sr,
    '--iters',
    str(a.sr),
    '--burn',
    burn,
    '--mc',
    '%.3f' % walk,
)
newton = '--fromavg 0 --mu .7 --share .3 --clip .15'.split()
step('train', 'train.done', 'newton.py', F('sr.npz'), F('train.npz'), *newton, '--iters', str(a.iters), '--nw', str(a.nw))
step('export', 'export.done', 'export.py', F('train.npz'), F('params.npz'), 'average', NDEV='1')
if a.until == 'train':
    sys.exit()
step('pocket', 'pocket.done', 'pocket.py', F('train.npz'))
step('crowd', 'crowd.done', 'crowd.py', F('train.npz'), '%.0f' % (60 * max(1, a.n / 26) ** 1.5))
if a.until == 'starts':
    sys.exit()
for i, seed in enumerate(a.seeds.split(','), 1):
    for size in map(int, a.sizes.split(',')):  # at large rs the chains mix slowly: the same ones go on until the R-hat gate passes
        out, name = F(f'score{i}.json'), f'score{i}_{size}'
        if os.path.exists(F(f'score{i}.done')) and os.path.exists(out):
            break
        step(name, name + '.done', 'score_fast.py', F('params.npz'), seed, out, *(['second'] if i == 2 else []), str(size), python=a.python)
        r = json.load(open(out))
        failed = [g['name'] for g in r['gates'] if g['status'] == 'fail'] + [g['name'] for g in r['physics_gates'] if not g['pass']]
        print(name, '%.2f +- %.2f' % (r['energy_per_site'] * 1e6, r['sigma_per_site'] * 1e6), 'failed gates:', failed, flush=True)
        shutil.copy(F(name + '.log'), F(f'score{i}.log'))
        if failed != ['rhat']:
            break
    open(F(f'score{i}.done'), 'w').write(name + '\n')
if a.own:
    step('own', 'own.done', 'direct.py', str(a.own), F('train.npz') + '@avg', START='random')
    print(open(F('own.log')).read())
if ',' in a.seeds:
    step('combine', 'combine.done', 'comb.py', F('score1.json'), F('score2.json'), os.path.abspath(a.instance), F('combined.json'), python=a.python)
    print(open(F('combine.log')).read())
