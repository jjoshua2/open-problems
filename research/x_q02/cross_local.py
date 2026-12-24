"""Local energy of the OTHER state on each directly sampled bank (for bidirectional reweighting).
cross_local/<bank>_block_XXXX.npz: eloc_other, kgrad_other, logpsi_other. Skips existing files; safe to rerun.
Alternates banks (by fraction done) and walks blocks in a bit-reversed order so any prefix of completed
blocks is spread evenly over the run (unbiased subsample if stopped early)."""
import numpy as np, glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import State
os.makedirs('cross_local', exist_ok=True)
S = {}
def order(fs):
    n = len(fs); bits = max(1, int(np.ceil(np.log2(max(n, 2)))))
    rev = lambda i: int(format(i, '0%db' % bits)[::-1], 2)
    return [fs[j] for j in sorted(range(n), key=rev)]
todo = {}
for bank in ('pr52', 'star'):
    fs = order(sorted(glob.glob(f'blocks_{bank}/block_*.npz')))
    todo[bank] = [f for f in fs if not os.path.exists('cross_local/' + bank + '_' + os.path.basename(f))]
done = {b: 0 for b in todo}
while any(todo.values()):
    # refresh lists occasionally so blocks written by running samplers are picked up
    bank = min([b for b in todo if todo[b]], key=lambda b: done[b])
    f = todo[bank].pop(0); done[bank] += 1
    o = 'cross_local/' + bank + '_' + os.path.basename(f)
    if os.path.exists(o): continue
    other = 'star' if bank == 'pr52' else 'pr52'
    if other not in S: S[other] = State(other)
    z = np.load(f); x = z['x'].reshape(-1, 42)
    out = S[other].local(x)
    C, BL = z['logpsi'].shape
    tmp = o + '.tmp.npz'
    np.savez(tmp, eloc_other=out['eloc'].reshape(C, BL), kgrad_other=out['kgrad'].reshape(C, BL), logpsi_other=out['logpsi'].reshape(C, BL))
    os.replace(tmp, o)
    if True:
        for b in ('pr52', 'star'):
            fs = order(sorted(glob.glob(f'blocks_{b}/block_*.npz')))
            todo[b] = [g for g in fs if not os.path.exists('cross_local/' + b + '_' + os.path.basename(g))]
print('done', flush=True)
