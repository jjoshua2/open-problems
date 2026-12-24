import numpy as np
z = np.load('ck/cij112.npz'); c = np.load('ci/ci_rs10.npz')
idx = {tuple(r): i for i, r in enumerate(c['D'].tolist())}
perm = np.array([idx[tuple(r)] for r in z['D'].tolist()])
sh = c['shell'][perm]; cc = c['c'][perm]
ratio = z['c'] / cc; print('ratio', ratio.min(), ratio.max(), 'shells', np.bincount(sh).tolist())
out = {k: z[k] for k in ['cusp','f0','flow','fs','ft','fv','h','p','u']}
out.update(cs=np.ones(int(sh.max())+1), c=cc, D=z['D'], Kwaves=z['Kwaves'], shell=sh, Kci=112, rs=10.)
np.savez('ck/start10_112.npz', **out)
