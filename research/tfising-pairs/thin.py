import numpy as np, sys; sys.path.insert(0, '/home/claude/verifier'); from qrec_verify.stats import rhat
a = np.fromfile('/home/claude/w/pairs/mix/mix.bin').reshape(-1, 256, 2)[1024:, :, 0]          # log psi of settled chains of #286's state
for th in (1, 2, 4, 8):
    w = 64 * th; v = []
    for i in range(0, 1024 - w + 1, w): v.append(rhat(np.concatenate([a[i + 1024 * k:i + 1024 * k + w][th - 1::th].T for k in range(4)]))['rhat'])      # four stretches 1,024 sweeps apart stand for 1,024 chains
    print(f'a sample every {th} sweeps: R-hat of 1,024 chains of 64 samples {np.mean(v):.4f} ({min(v):.4f} to {max(v):.4f}, {len(v)} sets)')
