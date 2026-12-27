"""Mean-field (unrestricted Hartree-Fock) Slater orbitals with numpy eigh; same file format as vmc mf."""
import numpy as np, struct, sys, argparse
ap = argparse.ArgumentParser()
ap.add_argument('--lx', type=int); ap.add_argument('--ly', type=int); ap.add_argument('--nf', type=int)
ap.add_argument('--U', type=float, default=8.0); ap.add_argument('--t2', type=float, default=0.0)
ap.add_argument('--bx', default='P'); ap.add_argument('--by', default='P')
ap.add_argument('--kind', default='af'); ap.add_argument('--m', type=float, default=0.8)
ap.add_argument('--period', type=int, default=8); ap.add_argument('--dir', type=int, default=0)
ap.add_argument('--g', type=float, default=-1.0); ap.add_argument('--out', required=True)
ap.add_argument('--field', type=float, default=0.0, help='boundary pinning field on open edges')
a = ap.parse_args()
Lx, Ly, Ns, Nf = a.lx, a.ly, a.lx*a.ly, a.nf
site = lambda x, y: x*Ly + y
T = np.zeros((Ns, Ns))
def nb(x, y, dx, dy):
    x2, y2 = x+dx, y+dy
    if x2 < 0 or x2 >= Lx:
        if a.bx == 'O': return None
        x2 %= Lx
    if y2 < 0 or y2 >= Ly:
        if a.by == 'O': return None
        y2 %= Ly
    return site(x2, y2)
for x in range(Lx):
    for y in range(Ly):
        i = site(x, y)
        for dx, dy, t in ((1, 0, 1.0), (0, 1, 1.0), (1, 1, a.t2), (1, -1, a.t2)):
            if t == 0: continue
            j = nb(x, y, dx, dy)
            if j is None or j == i: continue
            T[i, j] -= t; T[j, i] -= t
nu = np.full(Ns, Nf/Ns); nd = np.full(Ns, Nf/Ns)
for i in range(Ns):
    x, y = divmod(i, Ly)
    stag = -1 if (x+y) & 1 else 1
    if a.kind == 'af': mod = a.m*stag
    elif a.kind == 'stripe':
        c = x if a.dir == 0 else y
        mod = a.m*stag*np.cos(2*np.pi*c/a.period)
    else: mod = 0
    nu[i] += 0.5*mod; nd[i] -= 0.5*mod
mix = 0.3
for it in range(600):
    eu, vu = np.linalg.eigh(T + np.diag(a.U*nd))
    ed, vd = np.linalg.eigh(T + np.diag(a.U*nu))
    nun = (vu[:, :Nf]**2).sum(1); ndn = (vd[:, :Nf]**2).sum(1)
    diff = np.abs(nun-nu).sum() + np.abs(ndn-nd).sum()
    nu = (1-mix)*nu + mix*nun; nd = (1-mix)*nd + mix*ndn
    if diff < 1e-10: break
eu, vu = np.linalg.eigh(T + np.diag(a.U*nd))
ed, vd = np.linalg.eigh(T + np.diag(a.U*nu))
# orb[s] is Nf x Ns, row k = orbital k; s=0 down, s=1 up (matches vmc.cpp: s==1 uses vu)
orb_dn = vd[:, :Nf].T; orb_up = vu[:, :Nf].T
npair = Ns*(Ns-1)//2
v = np.zeros(1 + 2*npair + 2*Nf*Ns)
v[0] = a.g
v[1+2*npair:1+2*npair+Nf*Ns] = orb_dn.ravel()
v[1+2*npair+Nf*Ns:] = orb_up.ravel()
with open(a.out, 'wb') as f:
    f.write(struct.pack('4i', Lx, Ly, Ns, Nf)); f.write(struct.pack('i', len(v))); f.write(v.tobytes())
mz = 0.5*(nu-nd)
print(f"mf {a.kind} iters {it} E_HF/site {(eu[:Nf].sum()+ed[:Nf].sum()-a.U*np.dot(nu, nd))/Ns:.6f} max|m| {np.abs(mz).max():.3f}")
