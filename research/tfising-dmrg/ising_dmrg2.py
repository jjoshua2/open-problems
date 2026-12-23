#!/usr/bin/env python3
"""Resumable Z2-parity two-site DMRG (TeNPy) for the open L x L transverse-field Ising model.

Solves -sum XX - h sum Z with the parity conserved, in snake order. Saves the state after every sweep.
  python ising_dmrg.py L h SCHEDULE OUTDIR [--lanczos N] [--threads T]
SCHEDULE is a comma list chi:mixer, one item per sweep (left to right and back), e.g. 64:1e-4,128:1e-5,256:0
A finished run can be continued with a longer schedule: sweeps already done are skipped."""
import argparse, json, os, pickle, sys, time
ap = argparse.ArgumentParser()
ap.add_argument('L', type=int); ap.add_argument('h', type=float); ap.add_argument('schedule'); ap.add_argument('out')
ap.add_argument('--lanczos', type=int, default=4); ap.add_argument('--threads', type=int, default=1)
ap.add_argument('--init', help='state.pkl to start from'); ap.add_argument('--checkpoint-s', type=float, default=540)
a = ap.parse_args()
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = str(a.threads)
import numpy as np, warnings
from tenpy.algorithms import dmrg
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from tenpy.networks.mps import MPS
from tenpy.networks.site import SpinHalfSite
from tenpy.tools.misc import setup_logging
warnings.filterwarnings('ignore')

def model(L, h):
    n = L * L
    pos = {}
    for x in range(L):
        for k, y in enumerate(range(L) if x % 2 == 0 else range(L - 1, -1, -1)): pos[x, y] = x * L + k
    lat = Chain(n, SpinHalfSite(conserve='parity'), bc='open', bc_MPS='finite')
    class M(CouplingModel, MPOModel):
        def __init__(self):
            CouplingModel.__init__(self, lat, explicit_plus_hc=False)
            for x in range(L):
                for y in range(L):
                    for dx, dy in ((1, 0), (0, 1)):
                        if x + dx < L and y + dy < L:
                            i, j = sorted((pos[x, y], pos[x + dx, y + dy]))
                            self.add_coupling_term(-1., i, j, 'Sigmax', 'Sigmax')
                    self.add_onsite_term(-h, pos[x, y], 'Sigmaz')
            MPOModel.__init__(self, lat, self.calc_H_MPO())
    return M(), lat

if __name__ == '__main__':
    os.makedirs(a.out, exist_ok=True)
    n = a.L ** 2; M, lat = model(a.L, a.h)
    ck, meta = a.out + '/state.pkl', a.out + '/meta.json'
    done = []
    if os.path.exists(meta):
        done = json.load(open(meta))['sweeps']; psi = pickle.load(open(ck, 'rb'))
    elif a.init: psi = pickle.load(open(a.init, 'rb'))
    else: psi = MPS.from_product_state(lat.mps_sites(), ['up'] * n, bc='finite')
    sched = [(int(c), float(m)) for c, m in (s.split(':') for s in a.schedule.split(','))]
    def save(mid=False):
        with open(ck + '.tmp', 'wb') as f: pickle.dump(psi, f, protocol=5)
        os.replace(ck + '.tmp', ck)
        json.dump(dict(L=a.L, h=a.h, sweeps=done, mid_sweep_save=mid), open(meta + '.tmp', 'w')); os.replace(meta + '.tmp', meta)
    last = [time.time()]
    class Engine(dmrg.TwoSiteDMRGEngine):   # saves the state inside long sweeps too; a restart repeats that sweep from it
        def post_update_local(self, *args, **kw):
            super().post_update_local(*args, **kw)
            if time.time() - last[0] > a.checkpoint_s and not self.mixer:
                save(True); last[0] = time.time()
    eng = None
    for k, (chi, mix) in enumerate(sched):
        if k < len(done): continue
        t0, c0 = time.time(), time.process_time()
        par = {'mixer': mix > 0, 'mixer_params': {'amplitude': mix or 1e-5, 'decay': 1., 'disable_after': 10**6},
               'trunc_params': {'chi_max': chi, 'svd_min': 1e-10}, 'max_trunc_err': None, 'combine': False,
               'lanczos_params': {'N_min': 2, 'N_max': a.lanczos, 'P_tol': 1e-14, 'reortho': False},
               'max_N_for_ED': 0}
        if eng is None or mix > 0 or (k and sched[k-1][1] > 0):
            env = {} if eng is None else {'init_env_data': eng.env.get_initialization_data()}
            eng = Engine(psi, M, par)
        else:
            eng.trunc_params['chi_max'] = chi
        if mix > 0: eng.mixer_activate()
        eng.sweep()
        if mix > 0: eng.mixer_cleanup()
        E = float(eng.sweep_stats['E'][-1]) if eng.sweep_stats['E'] else float(eng.update_stats['E_total'][-1])
        psi.norm = 1.
        Em = float(np.real(M.H_MPO.expectation_value(psi))) if mix > 0 or k == len(sched) - 1 else E
        w = float(max(e.eps for e in eng.update_stats['err'][-2 * (n - 2):]))
        rec = dict(sweep=k, chi=max(psi.chi), mixer=mix, E=Em, e=Em / n, max_trunc=w, Smax=float(max(psi.entanglement_entropy())),
                   wall=round(time.time() - t0, 1), cpu=round(time.process_time() - c0, 1), at=time.strftime('%H:%M:%S'))
        done.append(rec); print(json.dumps(rec), flush=True)
        save(); last[0] = time.time()
