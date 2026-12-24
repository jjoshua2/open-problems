"""Final C-01 90e energy analysis on plateaued w90_base_cont samples (blocks >= 120).
Baseline = PR #152 state sampled by w90_base_cont; stack = C-01 stacked 3-body state (energy_defs 'stack', same as w90_stack_cont tag).
Reweighting: w = exp(2 F_stack) (samples drawn from |psi_base|^2)."""
import json, glob, sys, numpy as np
d = sys.argv[1] if len(sys.argv) > 1 else '.'
b0 = int(sys.argv[2]) if len(sys.argv) > 2 else 120
recs = {}
for p in sorted(glob.glob(d + '/e_plateau*.w*.jsonl')):
    for l in open(p):
        r = json.loads(l); recs[(r['b'], r['c'])] = r
R = sorted(recs.values(), key=lambda r: (r['b'], r['c']))
# b in the jsonl is 0-based within the subset file whose first block is b0 (1-based original)
OM = {(m['i']): m for m in json.load(open(d + '/order_map.json'))}
for r in R:
    m = OM[r['b']]; r['blk'] = m['block']; r['c'] = m['chain']
print('samples', len(R), 'blocks', sorted(set(r['blk'] for r in R)), 'chains', len(set(r['c'] for r in R)))
print('block counts', {u: sum(r['blk']==u for r in R) for u in sorted(set(r['blk'] for r in R))})
print('lp0 of evaluated: mean %.2f median %.2f min %.2f max %.2f' % (np.mean([r['lp0'] for r in R]), np.median([r['lp0'] for r in R]), min(r['lp0'] for r in R), max(r['lp0'] for r in R)))
def rhat_blocks(vals, keys_chain):
    # split R-hat over chains, using per-chain sequence of evaluated samples
    chains = {}
    for v, c in zip(vals, keys_chain): chains.setdefault(c, []).append(v)
    m = min(len(v) for v in chains.values())
    if m < 4: return float('nan')
    X = np.array([v[:m] for v in chains.values()]).T
    h = m // 2
    S = np.concatenate([X[:h], X[h:2*h]], axis=1); n = h
    W = S.var(0, ddof=1).mean(); B = n * S.mean(0).var(ddof=1)
    return float(np.sqrt(((n-1)/n*W + B/n)/W))
def block_se(vals, blocks):
    ub = np.unique(blocks); ms = np.array([np.mean([v for v, b in zip(vals, blocks) if b == u]) for u in ub])
    return ms.std(ddof=1)/np.sqrt(len(ms)) if len(ms) > 1 else float('nan')
def jk(S, fn):
    ub = sorted(set(r['blk'] for r in S)); est = []
    for u in ub:
        sub = [r for r in S if r['blk'] != u]; est.append(fn(sub))
    est = np.array(est); return np.sqrt((len(ub)-1)/len(ub)*np.sum((est-est.mean())**2))
def weights(S, t):
    F = np.array([r['F_'+t] for r in S]); lw = 2*(F - F.mean()); w = np.exp(lw - lw.max()); return w/w.sum()
def stats(S, label):
    print('==', label, 'n', len(S))
    bl = [r['blk'] for r in S]; ch = [r['c'] for r in S]
    E0 = np.array([r['E0'] for r in S]); Eg0 = np.array([r['Eg0'] for r in S])
    print('baseline E_lap  %.2f +- %.2f (block SE)  sd %.1f' % (E0.mean(), block_se(E0, bl), E0.std(ddof=1)))
    print('baseline E_grad %.2f +- %.2f (block SE)' % (Eg0.mean(), block_se(Eg0, bl)))
    kb = E0 - Eg0
    print('baseline kinetic balance T_lap - T_grad = %.2f +- %.2f (block SE); per-sample sd %.1f' % (kb.mean(), block_se(kb, bl), kb.std(ddof=1)))
    print('baseline energy split R-hat over chains (E_lap) %.4f; (E_grad) %.4f' % (rhat_blocks(list(E0), ch), rhat_blocks(list(Eg0), ch)))
    # chain ordering
    order = sorted(set(ch))
    idx = []
    for c in order:
        idx.append([i for i, r in enumerate(S) if r['c'] == c])
    for t in [k[2:] for k in S[0] if k.startswith('F_')]:
        Es = np.array([r['E_'+t] for r in S]); Egs = np.array([r['Eg_'+t] for r in S])
        def rewE(sub, key='E_'):
            w = weights(sub, t); return float(w @ np.array([r[key+t] for r in sub]))
        def gain(sub):
            return rewE(sub) - np.mean([r['E0'] for r in sub])
        w = weights(S, t); ess = 1/np.sum(w**2)/len(w)
        Er = w @ Es
        print('%-12s reweighted E_lap %.2f ; paired gain vs baseline %.2f +- %.2f (block jackknife) ; ESS %.3f (%d eff of %d)' % (t, Er, gain(S), jk(S, gain), ess, round(ess*len(w)), len(w)))
        Er_g = w @ Egs
        kb_s = float(w @ (Es - Egs))
        print('%-12s reweighted E_grad %.2f ; kinetic balance (reweighted T_lap - T_grad) %.2f' % (t, Er_g, kb_s))
        def gain_g(sub):
            return rewE(sub, 'Eg_') - np.mean([r['Eg0'] for r in sub])
        print('%-12s paired gain with gradient estimator %.2f +- %.2f' % (t, gain_g(S), jk(S, gain_g)))
        # R-hat of reweighted-relevant quantities: per-sample E_stack and weights
        print('%-12s split R-hat over chains: E_stack %.4f, F_stack %.4f' % (t, rhat_blocks(list(Es), ch), rhat_blocks([r['F_'+t] for r in S], ch)))
        top = np.sort(w)[::-1]
        print('%-12s max weight %.4f, top-5 weight share %.3f' % (t, top[0], top[:5].sum()))
        # per-block baseline and gain
        for u in sorted(set(bl)):
            sub = [r for r in S if r['blk'] == u]
            print('   block %d n %d base %.1f gain %.1f' % (u, len(sub), np.mean([r['E0'] for r in sub]), gain(sub) if len(sub) > 1 else float('nan')))
        # halves
        ubs = sorted(set(bl)); mid = ubs[len(ubs)//2]
        for nm, sub in [('first half blocks', [r for r in S if r['blk'] < mid]), ('second half blocks', [r for r in S if r['blk'] >= mid])]:
            if len(sub) > 3:
                w2 = weights(sub, t)
                print('   %s: n %d base %.2f gain %.2f ess %.3f' % (nm, len(sub), np.mean([r['E0'] for r in sub]), gain(sub), 1/np.sum(w2**2)/len(w2)))
        # dependence on baseline log|psi| (lagging chains)
        lp = np.array([r['lp0'] for r in S]); med = np.median(lp)
        for nm, sub in [('lp0 <= median', [r for r in S if r['lp0'] <= med]), ('lp0 > median', [r for r in S if r['lp0'] > med])]:
            if len(sub) > 3:
                w2 = weights(sub, t)
                print('   %s: n %d mean lp0 %.2f base %.2f gain %.2f ess %.3f' % (nm, len(sub), np.mean([r['lp0'] for r in sub]), np.mean([r['E0'] for r in sub]), gain(sub), 1/np.sum(w2**2)/len(w2)))
stats(R, 'all evaluated samples')
