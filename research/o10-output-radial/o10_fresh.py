# O-10 fresh draws, seed locked in claim protocol (2026122301)
import sys, time, hashlib
sys.argv = [sys.argv[0], '21_P_21_0_40']
from forecast import np, Path
from sample import draw, N, RS, state, from_patunz
start = time.process_time()
seed = 2026122301
par = from_patunz(np.load(state))
assert par[2][-1] == 0.
x = np.random.default_rng(seed + 77).random((24, N, 2))
x[1::2] = .5 + .14 * (x[1::2] - .5)
rows, rates = draw(seed, x, *par, 80)
assert np.isfinite(rows).all()
folder = Path('o10draws'); folder.mkdir(exist_ok=True)
np.savez_compressed(folder / '21_P_21_0_40.npz', rows=rows, rates=rates, seed=seed,
                    sha=hashlib.sha256(state.read_bytes()).hexdigest())
print('seed', seed, 'rates', rates.mean(0), 'time', time.process_time() - start, flush=True)
