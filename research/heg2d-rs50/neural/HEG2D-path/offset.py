# SPDX-License-Identifier: Apache-2.0
from evolve import *
from scipy.special import logsumexp
if __name__=='__main__':
    shifts=[]
    for name in ['path','deep']:
        a=np.array(json.loads((out/f'{name}.json').read_text())['a'])
        ratios=[]
        for s in trainids:
            z=np.load(out/f'fit_{name}_{s}.npz')
            ratios.append(logsumexp(z['l']+z['F']@a)-logsumexp(tuned(s)[:,:,0]))
        print(name,a,ratios)
        shifts.extend([*a,np.mean(ratios)])
    (out/'offset.json').write_text(json.dumps(shifts,indent=2))
