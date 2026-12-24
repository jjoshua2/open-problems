# Fresh draws 21P rs15 and rs40, seed locked in claim X-o10-width-law-muse
import sys, time, hashlib
cell = sys.argv[1]
sys.argv = [sys.argv[0], cell]
from forecast import np, Path
from sample import draw, N, RS, state, from_patunz
start = time.process_time()
seed = 2026122401
par = from_patunz(np.load(state))
assert par[2][-1] == 0.
x = np.random.default_rng(seed + 77).random((24, N, 2))
x[1::2] = .5 + .14 * (x[1::2] - .5)
rows, rates = draw(seed, x, *par, 80)
assert np.isfinite(rows).all()
folder = Path('/home/hatch/workspace/qmbl-o10-width/draws'); folder.mkdir(exist_ok=True)
np.savez_compressed(folder / (cell + '.npz'), rows=rows, rates=rates, seed=seed,
                    sha=hashlib.sha256(state.read_bytes()).hexdigest())
print(cell, 'seed', seed, 'rates', rates.mean(0), 'time', time.process_time() - start, flush=True)
