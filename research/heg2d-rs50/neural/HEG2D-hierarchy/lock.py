# SPDX-License-Identifier: Apache-2.0
import json
from equations import *
train=['21_P_21_0_75','37_P_37_0_40']
test=['21_P_21_0_30','26_P_13_13_30','37_P_37_0_30','42_P_21_21_30']
axes={f'M{j}':list(range(j+2)) for j in range(5)}
axes['bounded']=[0,1,2,6,7]
def lock():
    rows=[load(k)[1][1] for k in train]
    coeff=dict(reference=reference,rounded=rounded)
    for key,idx in axes.items():coeff[key]=fit(rows,idx)
    return {k:a.tolist() for k,a in coeff.items()}
if __name__=='__main__':
    d=lock()
    for k,a in d.items():print(k,np.round(a,4))
    path=Path('locked.json')
    if not path.exists():path.write_text(json.dumps(d,indent=2)+'\n')
    else:
        old=json.loads(path.read_text())
        for k,v in d.items():np.testing.assert_allclose(v,old[k],rtol=1e-5,atol=1e-5)
