import numpy as np, os
# O-08: kinetic balance <T_lap> = <T_grad> on the scored configurations (blocks >= burn), chain-scatter SE
U = 1e6/26
starts = ['uniform','crystal','compressed']
for burn in (1, 2):
    print('burn blocks', burn)
    allc = []; allt = []
    for s in starts:
        TL = []; TG = []
        for b in range(burn, 40):
            f = f'pilot_{s}/eblock_{b:03d}_s2.npz'
            if os.path.exists(f):
                z = np.load(f)
                if bool(z['complete']):
                    TL.append(z['tl'].reshape(-1, 16)); TG.append(z['tg'].reshape(-1, 16))
        tl = np.concatenate(TL); tg = np.concatenate(TG)
        d = tl - tg
        se = lambda A: A.mean(0).std(ddof=1)/np.sqrt(A.shape[1])
        print(f'  {s}: <T_lap> {tl.mean():.6e}  <T_grad> {tg.mean():.6e}  diff {d.mean():+.3e} +- {se(d):.3e} Ha ({d.mean()*U:+.2f} +- {se(d)*U:.2f} uHa/e), {abs(d.mean())/se(d):.2f} sigma, {d.size} cfgs')
        allc.append(d.mean(0)); allt.append((tl.mean(), tg.mean()))
    dc = np.concatenate(allc); se = dc.std(ddof=1)/np.sqrt(len(dc))
    print(f'  pooled: diff {dc.mean():+.3e} +- {se:.3e} Ha ({dc.mean()*U:+.2f} +- {se*U:.2f} uHa/e), {abs(dc.mean())/se:.2f} sigma')
