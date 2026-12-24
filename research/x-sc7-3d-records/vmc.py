"""Metropolis VMC of a CI state (optionally times a Jastrow), checkpointed per block.
python vmc.py state.npz rs out.npz nblocks steps_per_block [walkers] [seed]
state.npz: K, D, c"""
import numpy as np, sys, os, time, json
import heg

def load_state(fn):
    z = np.load(fn); return heg.CI(z['K'], z['D'], z['c']), z

def logabs(st, x, G):
    psi = st(x, G)[0]; return np.log(np.abs(psi))

def run(st, rs, out, nblocks, spb, walkers=256, seed=1, step=None):
    L, G = heg.box(rs); rng = np.random.default_rng(seed)
    step = step or 0.5 * L / rs**0 * 0.3
    if os.path.exists(out):
        z = np.load(out); x = z['x']; lp = z['lp']; done = int(z['done']); EL = list(z['EL']); LP = list(z['LP']); acc_hist = list(z['acc']); rng.bit_generator.state = json.loads(str(z['rng']))
    else:
        x = rng.random((walkers, 7, 3)) * L; lp = logabs(st, x, G); done = 0; EL = []; LP = []; acc_hist = []
        # burn in
        for it in range(200):
            x, lp, a = move(st, x, lp, G, L, step, rng)
    t0 = time.time()
    for b in range(done, done + nblocks):
        e_blk = []; l_blk = []; accs = []
        for it in range(spb):
            x, lp, a = move(st, x, lp, G, L, step, rng); accs.append(a)
            el, l, eg, psi = heg.local(st, x, rs); e_blk.append(el.real / 7); l_blk.append(l)
        EL.append(np.array(e_blk)); LP.append(np.array(l_blk)); acc_hist.append(np.mean(accs))
        np.savez(out, x=x, lp=lp, done=b+1, EL=np.array(EL), LP=np.array(LP), acc=np.array(acc_hist), rng=json.dumps(rng.bit_generator.state))
        E = np.array(EL); bm = E.mean(1)
        print(f'block {b+1} E {bm[-1]:.8f} running {bm.mean():.8f} +- {bm.std(ddof=1)/np.sqrt(len(bm)) if len(bm)>1 else 0:.2e} acc {np.mean(accs):.2f} [{time.time()-t0:.0f}s]', flush=True)

def move(st, x, lp, G, L, step, rng):
    n = len(x); acc = 0
    for j in range(7):
        prop = x.copy(); prop[:, j] = (prop[:, j] + step * rng.normal(size=(n, 3))) % L
        l2 = logabs(st, prop, G); u = np.log(rng.random(n)) < 2 * (l2 - lp)
        x[u] = prop[u]; lp[u] = l2[u]; acc += u.mean()
    return x, lp, acc / 7

if __name__ == '__main__':
    st, z = load_state(sys.argv[1]); rs = float(sys.argv[2]); out = sys.argv[3]
    nb, spb = int(sys.argv[4]), int(sys.argv[5]); w = int(sys.argv[6]) if len(sys.argv) > 6 else 256; seed = int(sys.argv[7]) if len(sys.argv) > 7 else 1
    step = float(os.environ.get('STEP', 0.3)) * heg.box(rs)[0]
    run(st, rs, out, nb, spb, w, seed, step)
