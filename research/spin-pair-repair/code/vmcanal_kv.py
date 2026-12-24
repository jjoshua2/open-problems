"""Kinetic/potential breakdown for vmctheta.py outputs that stored K and V (kinetic balance check)."""
import sys, os, numpy as np
d, name, tags = sys.argv[1], sys.argv[2], sys.argv[3].split(','); n = int(name.split('_')[1])
def blk(v):
    cm = np.nanmean(v, 0); return float(np.nanmean(v)), float(np.std(cm, ddof=1) / np.sqrt(len(cm)))
for tag in tags:
    p = f'{d}/{name}_{tag}.npz'
    if os.path.exists(p): z = np.load(p); st = 'final'
    else: z = np.load(f'{d}/{name}_{tag}.ckpt.npz'); st = 'ckpt'
    k = int(z['kept']) if 'kept' in z.files else len(z['E'])
    if 'K' not in z.files or len(z['K']) == 0: print(name, tag, 'no K/V stored'); continue
    K = z['K'][:k]; V = z['V'][:k]
    km, ke = blk(K); vm, ve = blk(V)
    print(name, tag, st, 'records', k, 'K/e %.1f +- %.1f  V/e %.1f +- %.1f uHa  -V/K %.4f' % (km / n * 1e6, ke / n * 1e6, vm / n * 1e6, ve / n * 1e6, -vm / km))
