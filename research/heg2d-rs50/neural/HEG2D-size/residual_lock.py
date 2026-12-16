# SPDX-License-Identifier: Apache-2.0
"""Independent endpoints for the 26-electron density law, plus a larger polarized cell."""
from star_law import *
folder=Path('residual')
def lock():
    def value(r):
        f=Path(f'cell/trishort{r}_results.json')
        return json.loads(f.read_text())['gains']['interaction']['value'][0]
    alpha=np.log(value(30)/value(42))/np.log(42/30)
    out={}
    for i,r in enumerate([16,50]):
        out['trishort'+str(r)]=dict(seed=1792000+i*100,r=r,canonical=150*(10/r)**(4/3),
            anchored=value(42)*(42/r)**(4/3),fit=value(42)*(42/r)**alpha,alpha=alpha)
    return out
def size():return dict(t31=plan(31,1,22,1792200))
if __name__=='__main__':
    print(lock(),size())
    save(folder/'endpoints.json',lock())
    save(root/'fourth.json',size())
