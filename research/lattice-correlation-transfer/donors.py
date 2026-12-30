"""Train strictly off-grid SU(2) sources, export normalized two-state matrix elements."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import tempfile
import time

import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes

# sites, width, particle count, lower and upper source, source multiplets
CASES = {
    'dimer': (2, 1, 2, 7.5, 8.5, 16),
    'hex': (6, 1, 0, .385, .615, 16),
    'chain': (24, 1, 20, 7.5, 8.5, 160),
    'P': (32, 4, 28, 7.5, 8.5, 128),
    'PO': (32, 4, 28, 7.5, 8.5, 128),
    'square': (64, 8, 0, .385, .615, 128),
}
for k in [1, 2, 3, 4, 6]:
    CASES[f'ring{k}'] = (100, 1, 0, (8*k-1)/80, (8*k+1)/80, 112)


def graph(job):
    n, w, ne = CASES[job][:3]
    steps = [(1,0,1), (2,0,2)] if w == 1 else [(1,0,1), (0,1,1), (1,1,2), (1,-1,2)]
    edges = set()
    for i in range(n):
        x, y = divmod(i, w)
        for dx, dy, k in steps:
            if ne and k==2:
                continue
            if x+dx >= n//w and job in ('chain','PO','dimer'):
                continue
            j = ((x+dx)%(n//w))*w+(y+dy)%w
            if i != j:
                edges.add((min(i,j), max(i,j), k))
    assert len(edges)==dict(dimer=1, hex=12, chain=23, P=64, PO=60, square=256).get(job, 200)
    return sorted(edges)


def train(job, budget, seed, scratch):
    start = time.process_time()
    wall = time.monotonic()
    n, width, ne, left, right, default = CASES[job]
    D = budget or default
    assert D <= (160 if width>1 else 256)
    origin = Path(scratch)
    def stamp(event, **data):
        print(json.dumps(dict(event=event, cpu=time.process_time()-start,
                              elapsed=time.monotonic()-wall, **data)), file=__import__('sys').stderr, flush=True)
    drv = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2, n_threads=1,
                     stack_mem=300_000_000)
    drv.bw.b.Random.rand_seed(seed)
    drv.initialize_system(n_sites=n, n_elec=ne, spin=0, heis_twos=-1 if ne else 1)
    edges = graph(job)
    def mpo(t):
        if ne:
            h = np.zeros((n,n))
            for i,j,_ in edges:
                h[i,j] = h[j,i] = -1.
            v = np.zeros((n,)*4)
            ii = np.arange(n)
            v[ii,ii,ii,ii] = t
            return drv.get_qc_mpo(h, v, iprint=0)
        expr = drv.expr_builder()
        for i,j,k in edges:
            expr.add_term('(T+T)0',[i,j],-np.sqrt(3.)*.5*(1. if k==1 else t))
        return drv.get_mpo(expr.finalize(adjust_order=False), iprint=0)
    def expect(a,h,b):
        return float(drv.expectation(a,h,b,iprint=0))
    def digest(state):
        state.info.save_data(str(origin/(state.info.tag+'-mps_info.bin')))
        files = sorted(p for p in origin.iterdir() if state.info.tag in p.name and p.is_file())
        assert files
        dig = hashlib.sha256()
        for p in files:
            dig.update(p.name.encode())
            dig.update(p.read_bytes())
        return [len(files), sum(p.stat().st_size for p in files), dig.hexdigest()]
    # Both schedules end on the same boundary. Freeze the left donor before continuing
    # a copy at the upper source coupling.
    sources = []
    energies = []
    archive = []
    for k, u in enumerate([left, right]):
        H = mpo(u)
        if k == 0:
            psi = drv.get_random_mps(tag='LEFTDNR', bond_dim=min(24,D))
            dims = [min(x,D) for x in (24,48,64,80)] + [D]*6
            noise = [1e-4]*3 + [1e-5]*2 + [1e-6]*2 + [0.]*3
        else:
            psi = drv.copy_mps(sources[0], 'RIGHTDNR')
            dims = [D]*6
            noise = [1e-5,1e-6,1e-7,0.,0.,0.]
        stamp('start', source=u, dims=dims)
        e = drv.dmrg(H, psi, n_sweeps=len(dims), bond_dims=dims, noises=noise,
                     thrds=[1e-8]*(len(dims)-4)+[1e-11]*4, tol=0, iprint=0)
        measured = expect(psi,H,psi)/n
        sources.append(psi)
        archive.append(digest(psi))
        energies.append(measured)
        stamp('source', source=u, sweep=e/n, expectation=measured)
        del H
    def matrix(H, scale=1.):
        return np.array([[expect(a,H,b)/scale for b in sources] for a in sources])
    S = matrix(drv.get_identity_mpo())
    assert abs(S.diagonal()-1).max()<1.e-8 and abs(S[0,1])<1+1.e-9
    stamp('overlap', signed=S[0,1])
    L = matrix(mpo(left), n)
    R = matrix(mpo(right), n)
    asym = max(abs(z[0,1]-z[1,0]) for z in (L,R,S))
    err = max(abs(L[0,0]-energies[0]),abs(R[1,1]-energies[1]))
    assert asym < 1.e-8 and err < 1.e-9, (asym,err)
    # A separately built Hamiltonian away from the two sources and test points.
    q = left+.31*(right-left)
    probe = matrix(mpo(q), n)
    linear = abs(probe-(.69*L+.31*R)).max()
    assert linear < 1.e-9, linear
    if job=='dimer':
        for u, val in zip([left,right],energies):
            assert abs(val-(u-np.sqrt(u*u+16))/4)<1.e-9
    if job=='hex':
        # Check each donor energy against direct diagonalization of a six-spin control only.
        for u,val in zip([left,right],energies):
            h = np.zeros((64,64))
            for i,j,k in edges:
                J = 1. if k==1 else u
                for a in range(64):
                    flip = ((a>>i)^(a>>j))&1
                    h[a,a] += J*(.25-.5*flip)
                    if flip:
                        h[a^(1<<i)^(1<<j),a] += .5*J
            assert abs(np.linalg.eigvalsh(h)[0]/6-val)<1.e-9
    stamp('checked', asym=asym, replay=err, linear=linear)
    return dict(job=job, D=D, seed=seed, n=n, ne=ne, width=width, left=left, right=right,
                edges=len(edges), archive=archive, source=energies, S=S.tolist(), L=L.tolist(), R=R.tolist(),
                probe=q, probe_matrix=probe.tolist(), asym=asym, replay=err, linear=linear,
                cpu=time.process_time()-start, wall=time.monotonic()-wall,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('job', choices=CASES)
    p.add_argument('--budget', type=int, default=0)
    p.add_argument('--seed', type=int, default=431)
    p.add_argument('--save', type=str)
    args = p.parse_args()
    if args.save:
        os.makedirs(args.save, exist_ok=False)
        data = train(args.job, args.budget, args.seed, args.save)
    else:
        with tempfile.TemporaryDirectory() as scratch:
            data = train(args.job, args.budget, args.seed, scratch)
    print(json.dumps(data, allow_nan=False))
