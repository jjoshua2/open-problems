"""Replay the research HEG physics tests on direct research ensembles.

This is a diagnostic only. It can reject a sample set but never qualify it.
Input archives are local arrays from the two samplers, never Python objects.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
from qrec_verify import continuum as C, external as EX, molecule as M, stats
from qrec_verify.heg_diagnostics import diagnose

CASES = {'square':(39,[390270,390271]),'radial3':(51,[510280,510281])}
ROOT = Path('followup')


def arrays(pr,seed):
    with np.load(f'{pr}/{seed}.npz',allow_pickle=False) as z:
        x,e,t,la,sign = [z[k] for k in ('x','e','t','logabs','sign')]
        g2 = z['g2'] if 'g2' in z.files else np.sum(z['g']**2,axis=2)
        if e.shape[0]!=64 or x.shape!=(*e.shape,42):
            raise ValueError('unexpected samples')
        if any(a.shape!=e.shape for a in (t,la,sign,g2)):
            raise ValueError('misaligned record')
        if not all(np.isfinite(a).all() for a in (x,e,t,la,sign,g2)):
            raise ValueError('nonfinite sample')
        if np.any(g2<0.) or not np.all(abs(sign)==1):
            raise ValueError('invalid gradient or sign')
        def spread(a):
            return C._spread([a[:,::8].reshape(64,-1,a.shape[2] if a.ndim==3 else 1)])
        return dict(compression_samples=spread(x),compression_t_lap=spread(t),
                    compression_logabs=spread(la),compression_e=spread(e), signs=spread(sign),
                    t_lap=t,t_grad=.5*g2,energy=e,gate_samples=x[:8,-1])


def replay(name):
    pr,seeds = CASES[name]
    target = ROOT/(name+'.py')
    archive = [arrays(pr,s) for s in seeds]
    if archive[0]['energy'].shape!=archive[1]['energy'].shape:
        raise ValueError('different chain lengths')
    ser = {k:np.concatenate([r[k] for r in archive]) for k in archive[0]}
    inst = json.loads(Path(f'{pr}/instance.json').read_text())
    inst['rows'] = []
    cell = C.cell_from_instance(inst)
    ew = C.Ewald.build(cell.A)
    state = EX.load_state('jax:'+str(target.resolve())+':build',str(Path(f'{pr}/params.npz').resolve()),inst)
    out = dict(diagnostic_only=True,qualified=False,seeds=seeds,instance_id=inst['instance_id'],
               source_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
               checkpoint_sha256=hashlib.sha256(Path(f'{pr}/params.npz').read_bytes()).hexdigest(),
               archive_shape=list(ser['energy'].shape),sampler='pooled independent native collective and single',
               scope='HEG physics replay, spread checks and residuals. No score or qualification.')
    try:
        seed = seeds[0]
        chunk = 8
        lp = ser['logpsi'] = jax.jit(C.logpsi_fn(state.model,state.variables))
        x = ser['gate_samples']
        comp = ser['compression_samples']
        # Re-evaluate all 4,096 spread signs and amplitudes with the isolated state.
        flat = comp.reshape(-1,42)
        logs = np.concatenate([np.asarray(lp(flat[i:i+64])) for i in range(0,len(flat),64)])
        err = np.max(abs(logs.real-ser['compression_logabs'].ravel()))
        phase = np.max(abs(np.exp(1j*logs.imag)-ser['signs'].ravel()))
        gates = [dict(name='spread_replay',positions=len(flat),log_error=float(err),
                      phase_error=float(phase),**{'pass':bool(max(err,phase)<1e-9)}),
                 C.hamiltonian_gate(cell,ew),
                 M.kinetic_estimators_gate(ser['t_lap'],ser['t_grad']),
                 *C.state_gates(lp,cell,x,seed=seed)]
        print(name,gates[0],flush=True)
        methods = ('revrev','fdpsi')
        captured = {}
        sigma = stats.sigma_estimates(ser['energy'])['sigma']
        gates.append(M.kinetic_paths(
            lambda m:C.local_energy_parts_fn(state.model,state.variables,cell,ew,m),
            C.spread_pick(comp,M.KINETIC_PATHS_SAMPLES),methods,chunk=chunk,sigma=sigma,
            recorded=C.spread_pick(ser['compression_t_lap'],M.KINETIC_PATHS_SAMPLES)[:,0],capture=captured))
        print(name,'kinetics',gates[-1]['pass'],flush=True)
        gates.extend(C.continuity_gates(lp,x,cell.n,cell.dim,C.heg_path_vector(cell),
                     length=C.spacing(cell),seed=seed,what=" along a cell diagonal"))
        gates.append(C.compression_gate(lp,comp,cell.n,cell.dim,cell=cell,seed=seed))
        out.update(checks=gates,diagnostics=diagnose(cell,ser,captured,methods,chunk,residuals=True),
                   energy_rhat=stats.rhat(ser['energy']),all_checks=all(g['pass'] for g in gates))
        print(name,[(g['name'],g['pass']) for g in gates],flush=True)
        (ROOT/'evidence'/f'{name}-replay.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    finally:
        state.close()


if __name__=='__main__':
    replay(sys.argv[1])
