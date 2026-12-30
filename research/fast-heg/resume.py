"""Save and resume for the official verifier's `score`, unmodified files, with one addition: finished blocks and the sampler state are saved
so that a killed run resumes where it stopped. vrun.py = op_verify.py with the same arguments; needs --out.
The save/resume lines are inserted into continuum.collect at run time; every line of the original is kept."""
import os, sys, inspect, pickle
VF = os.environ.get('VERIFIER', '/home/claude/vf'); sys.path.insert(0, VF)
import op_verify
from qrec_verify import continuum as CT
src = inspect.getsource(CT.collect)
src = src.replace('    done = refresh_attempted = refresh_accepted = 0\n', '    refresh_attempted = refresh_accepted = 0\n    done = 0\n')   # branch heg-burnin-refresh-issue5, same meaning
def ins(src, anchor, new, before=False):
    assert src.count(anchor) == 1, anchor
    return src.replace(anchor, new + anchor if before else anchor + new)
CK = sys.argv[sys.argv.index('--out') + 1] + '.ck'
EVERY = float(os.environ.get('CK_EVERY', '240'))
src = ins(src, '    done = 0\n', "    _s = _load((seed, n_chains, n_burn, thin, block, moves))\n    if _s: done = n_burn; burn_paths = 0.\n")
src = ins(src, '    stop = "budget"\n', """    if _s:
        key, x, la, step, _el = jnp.asarray(_s['key']), jnp.asarray(_s['x']), jnp.asarray(_s['la']), _s['step'], _s['el']
        e_blocks, tl_blocks, tg_blocks, l_blocks, m_blocks, comp, prev = _s['b']
        rep_x, rep_l, rep_n, rep_worst = _s['r']; rng.bit_generator.state = _s['rng']; t0 -= _el
        log(f"[resume] {sum(b.shape[1] for b in e_blocks) * n_chains} samples from the saved state")
    _last = time.perf_counter()
""")
src = ins(src, '        if time.perf_counter() - t0 > max_seconds:\n', """        if time.perf_counter() - _last > EVERY:
            _last = time.perf_counter()
            _save((seed, n_chains, n_burn, thin, block, moves), dict(key=np.asarray(key), x=np.asarray(x), la=np.asarray(la), step=step, el=_last - t0,
                b=(e_blocks, tl_blocks, tg_blocks, l_blocks, m_blocks, comp, prev), r=(rep_x, rep_l, rep_n, rep_worst), rng=rng.bit_generator.state))
""", before=True)
# the burn-in saves its own state: with one-electron moves it is N times longer and takes hours at 100 electrons and more
src = ins(src, "    while done < n_burn:                          # step tuned during burn-in only\n", """    _b = None if _s else _bload((seed, n_chains, n_burn, thin, block, moves)); _lb = time.perf_counter()
    if _b: key, x, la, step, done = jnp.asarray(_b[0]), jnp.asarray(_b[1]), jnp.asarray(_b[2]), _b[3], _b[4]; t0 -= _b[5]; log(f"[resume] burn-in from move {done}")
""", before=True)
src = ins(src, "        done += 50\n", """        if time.perf_counter() - _lb > EVERY:
            _lb = time.perf_counter(); _bsave((seed, n_chains, n_burn, thin, block, moves), (np.asarray(key), np.asarray(x), np.asarray(la), step, done, _lb - t0))
""")
def _bsave(tag, s):
    with open(CK + '.btmp', 'wb') as f: pickle.dump((tag, s), f)
    os.replace(CK + '.btmp', CK + '.burn'); print(f'[burn-in] move {s[4]} of {tag[2]}, {s[5]:.0f} s', flush=True)
def _bload(tag):
    if not os.path.exists(CK + '.burn'): return None
    with open(CK + '.burn', 'rb') as f: t, s = pickle.load(f)
    assert t == tag, (t, tag)
    return s
def _save(tag, s):
    with open(CK + '.tmp', 'wb') as f: pickle.dump((tag, s), f)
    os.replace(CK + '.tmp', CK)
def _load(tag):
    if not os.path.exists(CK): return None
    with open(CK, 'rb') as f: t, s = pickle.load(f)
    assert t == tag, (t, tag)
    return s
