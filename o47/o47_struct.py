import numpy as np, glob, sys, json
for d in sys.argv[1:]:
    bs = sorted(glob.glob(d + '/block_*.npz'))
    Z = [np.load(b) for b in bs]
    nb = len(Z)
    if nb < 3: print(d, nb); continue
    h = nb // 2
    out = [d.split('/')[-1], f'blocks {nb}']
    for k in ['logabs', 'rg', 'mind', 'nb015', 'nb025', 'cluster', 'm2']:
        X = np.concatenate([z[k] for z in Z[h:]])
        out.append(f'{k} {X.mean():.4f}')
    lp = np.concatenate([z['logabs'] for z in Z])
    out.append('lp_blocks ' + ' '.join(f'{v:.0f}' for v in np.concatenate([z['logabs'] for z in Z]).mean(1)[::max(1, nb // 12)]))
    out.append('acc %.3f' % np.mean([float(z['acc']) for z in Z[h:]]))
    print(' | '.join(out))
