import os, sys, json, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
import numpy as np
from model import make_cfg
from engine import Engine, SpinZero

def cfg_from(p, nup, ndn, rs):
    nl = sum(k.startswith('ws') for k in p)
    return make_cfg(nup=nup, ndn=ndn, rs=rs, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
                    As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2],
                    Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])

def main():
    tag, nup, rs, seed, nsamp, spin = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
    pf = f'/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/{tag}.npz'
    p = {k: np.asarray(v, float) for k, v in np.load(pf).items() if k != 'spin0'}
    c = cfg_from(p, nup, nup, rs)
    E = Engine(c, p, 'float')
    Ed = Engine(c, p, 'double')
    L = c.L * c.rs
    rng = np.random.default_rng(seed)
    nw = 256
    x = rng.uniform(size=(nw, 2 * c.n)) * L
    mc = float(os.environ.get('TAU', '0.002'))
    cap2 = 25 * (5 / c.rs) ** 1.55
    t0 = time.time()
    for t, steps in ((0.05, 60), (0.15, 60), (0.4, 80), (1.0, 200)):
        x, a = E.sample(p, x, t * mc, steps, cap2, seed + int(1e4 * t))
        print(f'burn t={t} acc={a:.3f}', flush=True)
    x, a = E.sample(p, x, mc, 800, cap2, seed + 99)
    print(f'burn main acc={a:.3f} elapsed={time.time()-t0:.1f}', flush=True)
    S = SpinZero(Ed, spin, bunch=32, exact=Ed) if spin else None
    blocks_p, blocks_s, blocks_w = [], [], []
    nblk = int(np.ceil(nsamp / nw))
    for i in range(nblk):
        x, a = E.sample(p, x, mc, int(os.environ.get('SKIP', '12')), cap2, seed + 1000 + i)
        ep = Ed.energy(p, x)[0] / c.n
        blocks_p.append(ep)
        if S is not None:
            es = S.energy(p, x)[0] / c.n
            lp = Ed.run(p, x, 0)[0]
            l0 = S.run(p, x, 0)[0]
            w = np.exp(2 * (l0 - lp))
            w = w / np.median(w)
            blocks_s.append(es)
            blocks_w.append(w)
        if i % 5 == 0:
            print(f'block {i}/{nblk} acc={a:.3f} parent_block={ep.mean():.8f} elapsed={time.time()-t0:.1f}', flush=True)
    ep = np.concatenate(blocks_p)
    # block means for error
    bp = np.array([b.mean() for b in blocks_p])
    out = {'tag': tag, 'seed': seed, 'n': int(len(ep)), 'parent_Ha_e': float(ep.mean()), 'parent_se': float(bp.std(ddof=1)/np.sqrt(len(bp)))}
    if S is not None:
        es = np.concatenate(blocks_s)
        w = np.concatenate(blocks_w)
        # reweighted mean and block jackknife
        def rw(es, w):
            return float((w * es).sum() / w.sum())
        out['spin_on_parent_Ha_e'] = float(es.mean())
        out['spin_reweighted_Ha_e'] = rw(es, w)
        bs = []
        for j in range(len(blocks_s)):
            ee = np.concatenate([blocks_s[k] for k in range(len(blocks_s)) if k != j])
            ww = np.concatenate([blocks_w[k] for k in range(len(blocks_w)) if k != j])
            bs.append(rw(ee, ww))
        bs = np.array(bs)
        out['spin_reweighted_se'] = float(np.sqrt((len(bs)-1)/len(bs) * ((bs-bs.mean())**2).sum()))
        out['weight_ess_frac'] = float(w.sum()**2 / (len(w) * (w*w).sum()))
        out['median_weight'] = float(np.median(w))
    print(json.dumps(out), flush=True)
    np.savez(f'/workspace/x_heg2d_dense/runs/{tag}_seed{seed}_spin{spin}.npz', parent=ep, **({'spin': np.concatenate(blocks_s), 'w': np.concatenate(blocks_w)} if S is not None else {}))

if __name__ == '__main__':
    main()
