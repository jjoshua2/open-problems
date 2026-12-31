"""python run_cells.py CELLS.txt [--hours 11.5]: a list of cells from start to entry on a GPU machine that nobody watches. Give the same command again after a stop of any kind: finished steps are
skipped, training, our own sampling and the verifier's run go on where they were. python run_cells.py CELLS.txt --table: only what is there so far.

CELLS.txt, one cell in a line (it is read again before every cell, so it may be edited while this runs):
    SOURCE INSTANCE.json FOLDER [options]        # SOURCE: trained state of another cell, also one from an earlier line; or `theory` (crystals, from the vibrations of the lattice)
The steps are those of train/cell.py of qmbl-gas-rounds (GAS_ROUNDS), each with FOLDER/step.log and, when finished, FOLDER/step.done:
start   SOURCE becomes a start for this cell (carry.py or start.py)
grow    with --grow: new numbers for the state (grow.py)
train   Newton steps (train.py)
ramp    crystals: the term that drives random starts towards order, if the state has none (ramp.py)
freeze  crystals: do random starts become crystals within the burn-in of the verifier (freeze.py)? If more than --frozen of them don't, the verifier's run is left out: it would fail
starts  do tight clusters of electrons come apart (starts.py)?
final   params.npz (final.py); logpsi: the verifier's own check of log psi
own     our own sampler (energy.py)
score   the verifier's sampler, gates and statistics (score.py), once for each seed, the second one with its second sampler
twin    with --twin INSTANCE: the same crystal as the state of the cell with both spins, in FOLDER_both
A step that fails is tried once more, with half as many walkers at once if the memory was too small; after that this cell is left and the next one begins. Several of these programs can work on one
list, each with its own card (CUDA_VISIBLE_DEVICES): a cell belongs to the one that has locked its folder.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
import fcntl
import json
import os
import re
import shlex
import signal
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROUNDS = os.path.abspath(os.environ.get('GAS_ROUNDS', os.path.join(HERE, '../qmbl-gas-rounds')))
VERIFIER = os.path.abspath(os.environ.get('VERIFIER', '/home/user/verifier_src'))
LATER = 75  # helpers.LATER: stopped because the time was over
say = lambda *a: print(time.strftime('%d %H:%M:%S'), *a, flush=True)


def options():
    ap = argparse.ArgumentParser(prog='line of CELLS.txt', exit_on_error=False)
    for k in ('source', 'instance', 'folder'):
        ap.add_argument(k)
    ap.add_argument('--iters', type=int, default=25)
    ap.add_argument('--nw', type=int, default=4096)
    ap.add_argument('--burn', type=int, default=100)
    ap.add_argument('--settle', type=float, default=0.4)
    ap.add_argument('--clip', type=float, default=0.2)
    ap.add_argument('--train', default='', help="more options of train.py, for example '--stat OTHER/train.npz.stat.npz --quiet 2'")
    ap.add_argument('--kinds', type=int, default=0)
    ap.add_argument('--liquid', action='store_true')
    ap.add_argument('--carry', default='', help="more options of carry.py, for example '--lifts --fresh'")
    ap.add_argument('--walkers', type=int, default=1024, help='of the start')
    ap.add_argument('--grow', default='', help="options of grow.py, for example '--order 2 --round'")
    ap.add_argument('--ramp', type=int, default=4096, help='walkers from which the ramp is made')
    ap.add_argument('--check', type=int, default=256, help='chains of the check with random starts')
    ap.add_argument('--clusters', type=int, nargs=2, default=[252, 5120], help='walkers and moves of the check with tight clusters')
    ap.add_argument('--frozen', type=float, default=0.3, help="largest share of random starts without order at the end of the burn-in for which the verifier's run is worth its time")
    ap.add_argument('--own', type=int, default=65536, help='samples of our own sampler')
    ap.add_argument('--samples', type=int, default=65536, help="of the run with the verifier's sampler")
    ap.add_argument('--seeds', default='101')
    ap.add_argument('--until', default='', help='last step')
    ap.add_argument('--twin', default='', help='instance with both spins')
    return ap


def joined(words):
    """options of other programs are one word each here, also a single one like '--lifts', which argparse would take for an option of its own"""
    out, rest = [], iter(words)
    for w in rest:
        out.append(f"{w}={next(rest, '')}" if w in ('--carry', '--grow', '--train') else w)
    return out


class Stop(Exception):
    """the time is over"""


class Failed(Exception):
    pass


class Cell:
    def __init__(s, a, end, python):
        s.a, s.end, s.python = a, end, python
        a.instance, a.folder = os.path.abspath(a.instance), os.path.abspath(a.folder)
        q = json.load(open(a.instance))
        s.n, s.lattice = int(q['params']['N_up']) + int(q['params']['N_dn']), q['lattice']
        s.crystal = not a.liquid and s.lattice in ('bcc', 'triangular', 'square')

    def path(s, name):
        return os.path.join(s.a.folder, name)

    def step(s, name, *cmd, python=None, env=None):
        """runs one step unless it is done; its last line"""
        log, done, shrink = s.path(name + '.log'), s.path(name + '.done'), s.path('shrink')
        last = lambda: ([v for v in open(log, errors='replace').read().split('\n') if v.strip()] or [''])[-1]
        for attempt in range(6):
            if os.path.exists(done):
                if s.a.until == name:
                    raise StopIteration
                return last() if os.path.exists(log) else ''
            left = s.end - time.time()
            if left < 60:
                raise Stop(f'no time for {name}')
            small = int(open(shrink).read()) if os.path.exists(shrink) else 0
            full = {**os.environ, 'STOP_AT': str(s.end - 30), 'SHRINK': str(small), 'GAS_ROUNDS': ROUNDS, 'VERIFIER': VERIFIER, **(env or {})}
            t, start = time.time(), os.path.getsize(log) if os.path.exists(log) else 0
            with open(log, 'a') as f:
                child = subprocess.Popen([python or sys.executable, '-u', *map(str, cmd)], cwd=HERE, env=full, stdout=f, stderr=subprocess.STDOUT, start_new_session=True)
                try:
                    code = child.wait(left + 15)  # those that save their work stop by themselves before
                except subprocess.TimeoutExpired:
                    code = LATER
                finally:  # also when this program is told to stop
                    if child.poll() is None:
                        os.killpg(child.pid, signal.SIGKILL)
                        child.wait()
            if code == LATER:
                raise Stop(f'{name} is not finished')
            if code == 0:
                open(done, 'w').write(f'{time.time() - t:.0f} s\n')
                say(os.path.basename(s.a.folder), name, 'done in %.0f s:' % (time.time() - t), last()[:220])
                if s.a.until == name:
                    raise StopIteration
                return last()
            text = open(log, errors='replace').read()[start:]
            memory = 'RESOURCE_EXHAUSTED' in text or 'out of memory' in text.lower()
            say(os.path.basename(s.a.folder), name, 'failed:', 'memory' if memory else last()[:220])
            if memory:
                open(shrink, 'w').write(str(small + 1))
            elif attempt:
                break
        raise Failed(name)

    def run(s):
        a, F, on = s.a, s.path, os.path.join(HERE, 'on_gpu.py')
        os.makedirs(a.folder, exist_ok=True)
        s.lock = open(F('lock'), 'w')
        try:
            fcntl.flock(s.lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise BlockingIOError
        if a.source == 'theory':
            s.step('start', on, 'start.py', a.instance, F('start.npz'), '--walkers', a.walkers)
        else:
            s.step('start', on, 'carry.py', a.source, a.instance, F('start.npz'), '--walkers', a.walkers, *(['--kinds', a.kinds] if a.kinds else []), *(['--liquid'] if a.liquid else []), *shlex.split(a.carry))
        if a.grow:
            s.step('grow', on, 'grow.py', F('start.npz'), F('grown.npz'), *shlex.split(a.grow))
        s.step('train', 'train.py', F('grown.npz' if a.grow else 'start.npz'), F('train.npz'), '--iters', a.iters, '--nw', a.nw, '--clip', a.clip, '--burn', a.burn, '--settle', a.settle, *shlex.split(a.train))
        T, hopeless = F('train.npz'), False
        if s.crystal:
            if 'p_ramp' not in np.load(T).files:
                s.step('ramp', on, 'ramp.py', T, F('ramped.npz'), '--walkers', a.ramp, *(['--share', 0.25] if s.lattice == 'bcc' else ['--late', 0.0725]))
                T = F('ramped.npz')
            s.step('freeze', on, 'freeze.py', T, a.check, max(2000, 20 * s.n))
            hopeless = unfrozen(F('freeze.log')) > a.frozen
        s.step('starts', on, 'starts.py', T, *a.clusters, env={'SLOTS': str(s.n)})  # clusters: lists would be too short
        cpu = {'JAX_PLATFORMS': 'cpu'}  # little work, but state.py on 64 configurations at once wants more memory than a card may have
        s.step('final', on, 'final.py', T, a.folder, env=cpu)
        s.logpsi()
        s.step('own', 'energy.py', T, a.own, F('own.json'), '--walkers', a.nw)
        if hopeless:
            return say(os.path.basename(a.folder), "the verifier's run is left out: %.2f of the random starts are no crystals at the end of the burn-in" % unfrozen(F('freeze.log')))
        for i, seed in enumerate(a.seeds.split(',')):
            s.step(f'score{i + 1}', 'score.py', a.instance, F('params.npz'), seed, F(f'score{i + 1}.json'), a.samples, *(['second'] if i else []), python=s.python)
        if a.twin:
            s.twin(T)

    def logpsi(s):
        F = s.path
        s.step('logpsi', os.path.join(VERIFIER, 'op_verify.py'), 'logpsi-check', '--instance-file', s.a.instance, '--state', f'jax:{ROUNDS}/state.py:build', '--params', F('params.npz'), '--configs', F('cfg.npz'), python=s.python, env={'JAX_PLATFORMS': 'cpu'})
        if not passed(F('logpsi.log')):
            raise Failed("logpsi (the verifier's check of log psi)")

    def twin(s, T):
        """the crystal as the state of the cell with both spins: as a function of the positions the same psi, so the verifier's run takes the recorded positions and computes the energies anew"""
        a, two = s.a, argparse.Namespace(**{**vars(s.a), 'instance': s.a.twin, 'folder': s.a.folder + '_both', 'until': '', 'twin': ''})
        t = Cell(two, s.end, s.python)
        blocks = t.path('score1.json.blocks')
        os.makedirs(blocks, exist_ok=True)
        t.step('train', os.path.join(ROUNDS, 'train/both.py'), T, two.instance, t.path('train.npz'))
        for name in os.listdir(s.path('score1.json.blocks')):
            if name.startswith(('smp_', 'burn_ck')) and not os.path.exists(os.path.join(blocks, name)):
                os.link(s.path('score1.json.blocks/' + name), os.path.join(blocks, name))
        t.step('final', os.path.join(HERE, 'on_gpu.py'), 'final.py', t.path('train.npz'), two.folder, env={'JAX_PLATFORMS': 'cpu'})
        t.logpsi()
        t.step('score1', 'score.py', two.instance, t.path('params.npz'), a.seeds.split(',')[0], t.path('score1.json'), a.samples, python=s.python)


def unfrozen(log):
    """share of random starts without order at the last look of freeze.py"""
    v = re.findall(r'^\s*\d+: ([\d.]+) not ordered', open(log).read(), re.M) if os.path.exists(log) else []
    return float(v[-1]) if v else float('nan')


def passed(log):
    """the last answer of the verifier's check of log psi"""
    return re.findall(r'"pass": (\w+)', open(log, errors='replace').read())[-1:] == ['true']


def report(folder):
    """one line: what is known of a cell"""
    F, out = lambda name: os.path.join(folder, name), [os.path.basename(folder) + ':']
    try:
        if os.path.exists(F('train.npz')):
            out.append('last step of the training %.2f +- %.2f' % tuple(np.load(F('train.npz'), allow_pickle=True)['log'][-1]))
    except Exception:  # a state made by both.py keeps the log of its source, one of start.py has none
        pass
    if os.path.exists(F('freeze.log')):
        out.append('not frozen %.3f' % unfrozen(F('freeze.log')))
    if os.path.exists(F('starts.log')):
        v = re.findall(r'far below ordinary log psi (\d+)', open(F('starts.log')).read())
        out.append('clusters left %s' % (v[-1] if v else '?'))
    if os.path.exists(F('logpsi.done')):
        out.append('log psi as given' if passed(F('logpsi.log')) else 'LOG PSI NOT AS GIVEN')
    if os.path.exists(F('own.json')):
        d = json.load(open(F('own.json')))
        out.append('own %.2f +- %.2f' % (d['energy'], d['error']))
    for i in range(1, 9):
        if os.path.exists(F(f'score{i}.json')):
            d = json.load(open(F(f'score{i}.json')))
            bad = [g['name'] + ' ' + g['status'] for g in d['gates'] if g['status'] != 'pass'] + [g['name'] + ' fail' for g in d.get('physics_gates', []) if not g.get('pass')]
            out.append('verifier, seed %s: %.2f +- %.2f, %s%s' % (d['seed'], d['energy_per_site'] * 1e6, d['sigma_per_site'] * 1e6, d['status'], ' (' + ', '.join(bad) + ')' if bad else ''))
    todo = [f[:-4] for f in sorted(os.listdir(folder)) if f.endswith('.log') and not os.path.exists(F(f[:-4] + '.done'))] if os.path.isdir(folder) else ['nothing yet']
    return ' | '.join(out + (['not finished: ' + ', '.join(todo)] if todo else []))


def lines(name):
    for line in open(name):
        words = shlex.split(line, comments=True)
        if words:
            yield words


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cells')
    ap.add_argument('--hours', type=float, default=1e4, help='time after which everything stops; the same command goes on from there')
    ap.add_argument('--python', default=os.environ.get('VERIFIER_PYTHON', sys.executable), help='interpreter with the versions of jax and numpy the verifier asks for')
    ap.add_argument('--table', action='store_true')
    a = ap.parse_args()
    os.environ.setdefault('JAX_COMPILATION_CACHE_DIR', os.path.expanduser('~/.jax_cache'))
    if a.table:
        for words in lines(a.cells):
            for folder in (words[2], words[2] + '_both'):
                if os.path.isdir(folder):
                    print(report(folder))
        sys.exit()

    def stop(*_):
        raise Stop('told to stop')

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    end, seen, why = time.time() + 3600 * a.hours, {}, 'nothing left to do'  # seen: what became of a line
    try:
        while True:
            busy = False
            for words in list(lines(a.cells)):
                key = ' '.join(words)
                if key in seen:
                    continue
                try:
                    o = options().parse_args(joined(words))
                    if o.source != 'theory' and not os.path.exists(o.source):
                        continue  # perhaps made by a later line or by another of these programs
                    o.source = o.source if o.source == 'theory' else os.path.abspath(o.source)
                    cell = Cell(o, end, a.python)
                    if time.time() > end - 60:
                        raise Stop('time is over')
                    try:
                        cell.run()
                        seen[key] = 'finished'
                    except StopIteration:
                        seen[key] = 'finished as far as asked'
                    say(report(o.folder), '' if not o.twin or not os.path.isdir(o.folder + '_both') else '\n' + report(o.folder + '_both'))
                except BlockingIOError:  # another of these programs works on it
                    continue
                except Failed as e:
                    seen[key] = f'left at {e}'
                    say(o.folder, 'left:', e, 'failed, see its log; the next start of this program tries again')
                except (argparse.ArgumentError, SystemExit, OSError, ValueError, KeyError) as e:
                    seen[key] = 'cannot run'
                    say('this line cannot run:', key, '|', repr(e)[:300])
                busy = True
                break  # the list is read again
            if busy:
                continue
            left = [w for w in lines(a.cells) if ' '.join(w) not in seen]
            if not any(w[0] == 'theory' or os.path.exists(w[0]) for w in left):  # none that another of these programs is working on: what is left waits for states that nobody makes
                why += '; sources that do not exist: ' + ', '.join(sorted({w[0] for w in left})) if left else ''
                break
            if time.time() > end - 60:
                raise Stop('time is over')
            time.sleep(30)
    except Stop as e:
        why = f'{e}; the same command goes on from here'
    say(why)
    for words in lines(a.cells):
        for folder in (words[2], words[2] + '_both'):
            if os.path.isdir(folder):
                print(report(folder), flush=True)
