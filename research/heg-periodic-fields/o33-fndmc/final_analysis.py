"""O-33 final analysis: population bias, projection-length convergence, time-step check, VMC comparison."""
import numpy as np, glob, json
out = {}
rows = []
def load(f):
    z = np.load(f); return z['rec'], int(z['burn']), int(z['tau'])
def meas(rec, burn, t0=None, tau=30):
    E = rec[burn:, :, 0] if t0 is None else rec[int(round(t0/tau)):, :, 0]
    m = E.mean(0); return float(m.mean()), float(m.std(ddof=1)/np.sqrt(len(m))), len(m)
print('tau=30 measurement window (pilot burn 5200 a.u., 38400 a.u. measured)')
res30 = {}
for f in sorted(glob.glob('runs/t30_*.series.npz'), key=lambda s: int(s.split('_w')[1].split('_')[0])):
    rec, burn, tau = load(f); size = int(f.split('_w')[1].split('_')[0])
    m, s, R = meas(rec, burn)
    E = rec[burn:, :, 0]; h = len(E)//2
    d = E[h:].mean(0) - E[:h].mean(0)
    res30[size] = (m, s, R)
    cum = []
    for T0 in [5200, 9000, 15000, 24000, 33000]:
        a, b, _ = meas(rec, burn, T0, tau); cum.append(f'{T0}:{a:.2f}+-{b:.2f}')
    print(f'  Nw={size:5d} reps={R:2d}  E={m:.2f} +- {s:.2f}   half2-half1={d.mean():+.2f}+-{d.std(ddof=1)/np.sqrt(R):.2f}   cumulative from T0: ' + '  '.join(cum))
xs = np.array(sorted(res30)); y = np.array([res30[s][0] for s in xs]); e = np.array([res30[s][1] for s in xs])
A = np.c_[np.ones(len(xs)), 1.0/xs]; W = np.diag(1/e**2)
cov = np.linalg.inv(A.T@W@A); p = cov@A.T@W@y; chi = float((((y-A@p)/e)**2).sum())
w = 1/e**2; c = float((w*y).sum()/w.sum()); cc = float((((y-c)**2)*w).sum())
print(f'  1/Nw fit: Einf = {p[0]:.2f} +- {np.sqrt(cov[0,0]):.2f}, slope = {p[1]:.1f} +- {np.sqrt(cov[1,1]):.1f} uHa/e per (1/walker), chi2/dof = {chi:.2f}/3')
print(f'  constant fit: {c:.2f} +- {np.sqrt(1/w.sum()):.2f}, chi2/dof = {cc:.2f}/4')
# exclude 64
A2 = A[1:]; W2 = W[1:, 1:]; cov2 = np.linalg.inv(A2.T@W2@A2); p2 = cov2@A2.T@W2@y[1:]
print(f'  1/Nw fit excluding Nw=64: Einf = {p2[0]:.2f} +- {np.sqrt(cov2[0,0]):.2f}, slope = {p2[1]:.1f} +- {np.sqrt(cov2[1,1]):.1f}')
big = [256, 512, 1024]; wb = np.array([1/res30[s][1]**2 for s in big]); yb = np.array([res30[s][0] for s in big])
print(f'  inverse-variance mean of Nw=256,512,1024: {(wb*yb).sum()/wb.sum():.2f} +- {np.sqrt(1/wb.sum()):.2f}')
print('tau=60 checks')
for f in sorted(glob.glob('runs/t60_*.series.npz') + glob.glob('runs/repro_*.series.npz')):
    rec, burn, tau = load(f); m, s, R = meas(rec, burn)
    print(f'  {f.split("/")[-1]}: tau={tau} E={m:.2f} +- {s:.2f} reps={R} steps_total={len(rec)}')
print('VMC baselines (own JAX Metropolis, 32 chains x 500 snapshots, seed 3300201)')
for n in ['paired17', 'all23', 'beyond']:
    Es = np.load(f'vmc_{n}_3300201.npy'); mc = Es.mean(0)
    print(f'  {n}: {Es.mean():.2f} +- {mc.std(ddof=1)/np.sqrt(len(mc)):.2f}')
