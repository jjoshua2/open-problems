import numpy as np, sys
sys.path.insert(0, 'src')
from ed import cluster
from ansatz import *
for Lx, Ly, bc in [(3, 4, 'O'), (3, 4, 'P'), (4, 4, 'O'), (4, 3, 'O')]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    st, S = configs(N)
    z = np.load(f'src/ed_{Lx}x{Ly}_{bc}.npz') if Lx*Ly!=12 or True else None
    try:
        z = np.load(f'src/ed_{Lx}x{Ly}_{bc}.npz'); e0 = z['e0'] / N
    except Exception:
        e0 = float('nan')
    sub = np.array([(x + 2 * y) % 3 for x, y in co])
    print('==', Lx, Ly, bc, 'E0', e0, 'bonds', len(b))
    for gauge in ['pi', '0']:
      for ax in (1, -1):
        for ay in (1, -1):
            h = hopping(co, b, Lx, Ly, bc, gauge, ax, ay)
            f, gap, ev = proj_f(h)
            for marsh in (True, False):
                psi = det_amp(f, S, marsh)
                if np.abs(psi).max() == 0: continue
                E = energy_var(psi, st, b, N)
                line = f'  gauge {gauge} ax {ax} ay {ay} marsh {int(marsh)} gap {gap:.3f} E {E:.6f}'
                # times 120 phase
                for sc in (1, -1):
                    ph = np.exp(1j * sc * 2 * np.pi / 3 * (S * sub[None, :]).sum(1) / 2)
                    E2 = energy_var(psi * ph, st, b, N)
                    line += f' | x120({sc}) {E2:.6f}'
                print(line)
