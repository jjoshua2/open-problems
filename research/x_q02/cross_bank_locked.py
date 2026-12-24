"""Same as cross_local.py but restricted to one bank (argv[1]) so two workers can run in parallel without racing."""
import numpy as np, glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import State
import time
bank = sys.argv[1]
os.makedirs('cross_local', exist_ok=True)
def order(fs):
    n = len(fs); bits = max(1, int(np.ceil(np.log2(max(n, 2)))))
    rev = lambda i: int(format(i, '0%db' % bits)[::-1], 2)
    return [fs[j] for j in sorted(range(n), key=rev)]
other = 'star' if bank == 'pr52' else 'pr52'
S = State(other)
while True:
    fs = order(sorted(glob.glob(f'blocks_{bank}/block_*.npz')))
    todo = [f for f in fs if not os.path.exists('cross_local/' + bank + '_' + os.path.basename(f))]
    if not todo: break
    f = None
    for g in todo:
        lk = 'cross_local/.' + bank + '_' + os.path.basename(g) + '.lock'
        try:
            fd = os.open(lk, os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.close(fd); f = g; break
        except FileExistsError:
            if time.time() - os.path.getmtime(lk) > 900: os.remove(lk)
    if f is None: time.sleep(5); continue
    o = 'cross_local/' + bank + '_' + os.path.basename(f)
    t0 = time.time()
    z = np.load(f); x = z['x'].reshape(-1, 42)
    out = S.local(x)
    C, BL = z['logpsi'].shape
    tmp = o + '.tmp.npz'
    np.savez(tmp, eloc_other=out['eloc'].reshape(C, BL), kgrad_other=out['kgrad'].reshape(C, BL), logpsi_other=out['logpsi'].reshape(C, BL))
    os.replace(tmp, o)
    try: os.remove(lk)
    except OSError: pass
    print(bank, os.path.basename(f), 'sec', round(time.time()-t0, 1), 'left', len(todo)-1, flush=True)
print('done', bank, flush=True)
