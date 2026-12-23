"""Population x projection-length table from stored per-step DMC series.
Projection time T is measured from the start of the run (walker initialisation), in a.u.
For each run and each window [T1, T2] the per-replica mean mixed energy is averaged;
error bar = std over replicas / sqrt(reps)."""
import numpy as np, json, glob, sys

def load(f):
    z = np.load(f); return z['rec'], int(z['burn']), int(z['tau'])

def window(rec, tau, T1, T2):
    i1 = int(round(T1 / tau)); i2 = min(int(round(T2 / tau)), rec.shape[0])
    seg = rec[i1:i2, :, 0]
    m = seg.mean(0)
    return m.mean(), m.std(ddof=1) / np.sqrt(len(m)), i2 - i1

if __name__ == '__main__':
    files = sys.argv[1:]
    edges = [0, 1500, 3000, 4500, 6000, 9000, 12000, 18000, 24000, 30000, 36000, 43600]
    print('windowed energies (rows: runs, cols: projection windows from run start, a.u.)')
    hdr = 'run'.ljust(22) + ''.join(f'{edges[i]}-{edges[i+1]}'.rjust(17) for i in range(len(edges)-1))
    print(hdr)
    for f in files:
        rec, burn, tau = load(f)
        row = f.split('/')[-1].replace('.series.npz', '').ljust(22)
        for i in range(len(edges)-1):
            if edges[i] >= rec.shape[0] * tau: row += ' ' * 17; continue
            m, s, n = window(rec, tau, edges[i], edges[i+1])
            row += f'{m:10.2f}+-{s:4.2f}'.rjust(17)
        print(row)
    print()
    print('cumulative from T0 to end of run')
    starts = [3000, 4500, 5200, 6000, 9000, 12000, 15000]
    print('run'.ljust(22) + ''.join(f'T0={s}'.rjust(17) for s in starts))
    for f in files:
        rec, burn, tau = load(f)
        row = f.split('/')[-1].replace('.series.npz', '').ljust(22)
        for s in starts:
            m, se, n = window(rec, tau, s, rec.shape[0] * tau)
            row += f'{m:10.2f}+-{se:4.2f}'.rjust(17)
        print(row)
