"""O-04 part 3 analysis: spatial profiles of disjoint spin-quadrupole bond correlations, 64e (and 128e where banks exist).
For each state: raw profile g_raw(R) = sum of Re[M_a conj(M_b)] over disjoint bond pairs with midpoint separation in bin R, per pair;
connected profile g_conn(R) = same minus the split-sample disconnected part Re[m_a conj(m_b)] (decay_conn.py, means from the other half of chains).
Also N * sum_R S(R), which equals the global disjoint sum D of lowq/phase.md (raw: before mean subtraction).
Errors: jackknife over chains. Summaries: tail mean over R >= Rtail, and the fraction of the absolute profile weight beyond Rtail."""
import env, sys, json
from pathlib import Path
import numpy as np
bankdir = Path('o04/banks'); out = Path('o04/data')

def jk_ratio(num, den):
    """num, den: (nch, nbin) per-chain sums. returns ratio and jackknife se per bin."""
    k = len(num)
    full = num.sum(0) / np.maximum(den.sum(0), 1e-300)
    reps = []
    for i in range(k):
        m = np.arange(k) != i
        reps.append(num[m].sum(0) / np.maximum(den[m].sum(0), 1e-300))
    reps = np.array(reps)
    return full, reps.std(0, ddof=1) * np.sqrt(k - 1), reps

def jk_scalar(vals_fn, k):
    full = vals_fn(np.ones(k, bool))
    reps = np.array([vals_fn(np.arange(k) != i) for i in range(k)])
    return float(full), float(reps.std(ddof=1) * np.sqrt(k - 1))

def analyse(key, rtail=6.0):
    z = np.load(bankdir / ('decay' + key + '.npz'))
    raw = z['raw']; cnt = z['cnt']; redges = z['redges']; n = int(z['n'])
    nconf = raw.shape[0] * 0 + 1
    Rc = 0.5 * (redges[:-1] + redges[1:])
    res = dict(n=n, R=Rc.tolist())
    g, se, _ = jk_ratio(raw, cnt)
    res['raw_per_pair'] = g.tolist(); res['raw_per_pair_se'] = se.tolist()
    k = len(raw)
    # N-scaled global sums, per configuration: raw sums are totals over the configs of the chain; divide by configs per chain
    dz = bankdir / ('dconn' + key + '.npz')
    y = np.load(bankdir / ('race' + key + '.npy'), mmap_mode='r')
    ncfg_chain = np.full(k, len(range(0, y.shape[1], int(z['stride']))), float)
    if dz.exists():
        d = np.load(dz); assert np.allclose(d['ncfg'], ncfg_chain)
    def scaled(arr, mask, per):
        return n * arr[mask].sum() / per[mask].sum()
    if ncfg_chain is None:
        # configs per chain from stride: recover from cnt? not stored; use equal counts (all chains same)
        ncfg_chain = np.ones(k)
    tot, totse = jk_scalar(lambda m: scaled(raw, m, ncfg_chain), k)
    res['N_sum_raw'] = [tot, totse]
    if dz.exists():
        d = np.load(dz)
        assert np.allclose(d['raw'], raw), 'dconn raw differs from decay raw'
        conn = d['raw'] - d['disc']
        gc, sec, _ = jk_ratio(conn, d['cnt'])
        res['conn_per_pair'] = gc.tolist(); res['conn_per_pair_se'] = sec.tolist()
        res['disc_per_pair'] = (d['disc'].sum(0) / d['cnt'].sum(0)).tolist()
        t, tse = jk_scalar(lambda m: scaled(conn, m, d['ncfg']), k)
        res['N_sum_conn'] = [t, tse]
        t, tse = jk_scalar(lambda m: scaled(d['raw'], m, d['ncfg']), k)
        res['N_sum_raw_check'] = [t, tse]
        # tail summaries on connected per-pair profile
        tail = Rc >= rtail
        def tailmean(m):
            num = conn[m].sum(0)[tail]; den = d['cnt'][m].sum(0)[tail]
            return num.sum() / den.sum()
        res['conn_tail_mean_per_pair'] = list(jk_scalar(tailmean, k))
        def tailabs(m):
            gg = conn[m].sum(0) / d['cnt'][m].sum(0)
            w = d['cnt'][m].sum(0)
            return (np.abs(gg[tail]) * w[tail]).sum() / (np.abs(gg) * w).sum()
        res['conn_abs_weight_frac_tail'] = list(jk_scalar(tailabs, k))
        def mid(m):
            gg = conn[m].sum(0) / d['cnt'][m].sum(0)
            sel = (Rc >= 1.5) & (Rc < 3.0)
            return np.abs(gg[sel]).mean()
        res['conn_short_absmean'] = list(jk_scalar(mid, k))
    tail = Rc >= rtail
    def tailmean_raw(m):
        return raw[m].sum(0)[tail].sum() / cnt[m].sum(0)[tail].sum()
    res['raw_tail_mean_per_pair'] = list(jk_scalar(tailmean_raw, k))
    return res

if __name__ == '__main__':
    keys = sys.argv[1:] or ['PM30', 'PM31', 'PM32', 'PM33', 'stripe30', 'stripe31', 'stripe32', 'stripe33', 'LPM30_0', 'LPM31_0', 'LPM32_0', 'LPM33_0', 'Lstripe30_0', 'Lstripe31_0', 'Lstripe32_0', 'Lstripe33_0']
    allres = {}
    for key in keys:
        if not (bankdir / ('decay' + key + '.npz')).exists():
            print('missing', key); continue
        r = analyse(key); allres[key] = r
        line = f"{key} n {r['n']} N*sum raw {r['N_sum_raw'][0]:.4f} ± {r['N_sum_raw'][1]:.4f}"
        if 'N_sum_conn' in r:
            line += f"  N*sum conn {r['N_sum_conn'][0]:.4f} ± {r['N_sum_conn'][1]:.4f}  conn tail(R>=6) per pair {r['conn_tail_mean_per_pair'][0]*1e9:.2f} ± {r['conn_tail_mean_per_pair'][1]*1e9:.2f} e-9"
        line += f"  raw tail per pair {r['raw_tail_mean_per_pair'][0]*1e9:.2f} ± {r['raw_tail_mean_per_pair'][1]*1e9:.2f} e-9"
        print(line)
        print('   R        ', ' '.join(f'{x:6.2f}' for x in r['R']))
        print('   raw*1e9  ', ' '.join(f'{x*1e9:6.2f}' for x in r['raw_per_pair']))
        if 'conn_per_pair' in r:
            print('   conn*1e9 ', ' '.join(f'{x*1e9:6.2f}' for x in r['conn_per_pair']))
            print('   cse*1e9  ', ' '.join(f'{x*1e9:6.2f}' for x in r['conn_per_pair_se']))
    (out / 'decay.json').write_text(json.dumps(allres, indent=1))
