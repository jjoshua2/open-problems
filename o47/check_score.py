import os, sys, time
os.chdir('/workspace/o47_marginal_start/research/heg2d-rs50/neural/HEG2D-size')
sys.path.insert(0, '/workspace/o47_marginal_start')
B='/workspace/o47_marginal_start/research/heg2d-rs50/neural/'
sys.path[1:1] = [B+'HEG2D-size', B, B+'HEG2D-tangent', B+'HEG2D-mixed', B+'HEG2D-response', B+'HEG2D-repair', B+'HEG2D-hierarchy', B+'HEG2D-density', B+'HEG2D-transfer', B+'HEG2D-expansion', B+'HEG2D-balance/balance']
import numpy as np
import score_arms as SA
import adjust_score as asc
name = 'newlong'
ev = np.load(f'adjust/{name}_eval.npz')
rows = ev['rows'].reshape(-1, 106)
sh = ev['shift'].ravel()
S = SA.Scorer()
t = time.time()
out = S.arms_from_rows(rows)
print('time', time.time() - t)
arch, pres, tt = asc.trials(name)
for k in [k for k in SA.KEYS if k != 'shape_solo']:
    a = arch[k].reshape(-1, 2)
    mine = out[k]
    d_lw = mine[:, 0] - 2 * sh - a[:, 0]
    print(k, 'lw diff max (after shift)', np.abs(d_lw - d_lw[0]).max(), 'E diff max', np.abs(mine[:, 1] - a[:, 1]).max())
# from positions directly
L = S.L
xu = rows[:16, 2:54]
o2, nat = S.arms(xu)
for k in [k for k in SA.KEYS if k != 'shape_solo']:
    print('direct', k, 'E diff', np.abs(o2[k][:, 1] - out[k][:16, 1]).max(), 'lw diff', np.abs((o2[k][:, 0] - out[k][:16, 0]) - (o2[k][:, 0] - out[k][:16, 0])[0]).max())
