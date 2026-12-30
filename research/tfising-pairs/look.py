import numpy as np, sys
a = np.fromfile(sys.argv[1]).reshape(-1, int(sys.argv[2]), 2); cut = int(sys.argv[3])
sys.path.insert(0, sys.argv[4]); from qrec_verify.stats import rhat                # VERIFIER directory of research-index (2.10.0): its own split R-hat, bulk and folded
rr = lambda z: rhat(z.T)['rhat']
for k, n in enumerate(('log psi', '|m|')):
    y = a[:, :, k]; print(n, 'chain mean per 256 sweeps:', np.round([y[i:i + 256].mean() for i in range(0, len(y) - 255, 256)], 4)); y = y[cut:]; T = len(y); d = y - y.mean()
    f = np.fft.rfft(d, 2 * T, axis=0); c = np.fft.irfft(abs(f) ** 2, axis=0)[:T].mean(1) / np.arange(T, 0, -1); r = c / c[0]
    tau, M = 1., 0
    for M in range(1, T // 2):
        tau += 2 * r[M]
        if M > 5 * tau / 2: break
    print(f'  integrated autocorrelation time {tau:.0f} sweeps (window {M})')
    for w in (64, 128, 256, 512, 1024, 2048):
        v = [rr(y[i:i + w]) for i in range(0, T - w + 1, w)]
        if v: print(f'  split R-hat over {w} sweeps: mean {np.mean(v):.4f}, range {min(v):.4f} to {max(v):.4f}')
