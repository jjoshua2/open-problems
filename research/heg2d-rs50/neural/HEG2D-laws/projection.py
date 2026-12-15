# SPDX-License-Identifier: Apache-2.0
"""Project the compact wavefunction drift onto the six charge kernels."""
from laws import *
from evolve import kernel
from finite_coupled import bound,widths

def chunk(arg):
    s,i=arg
    with np.load(f'path/phys{s}.npz') as z:
        x,u=z['x'][i:i+400],z['u'][i:i+400]
    g,tr=[],[]
    for b in widths:
        _,G,H,_=kernel(x,np.zeros_like(u),b)
        g.append(G)
        tr.append(np.trace(H,axis1=1,axis2=2))
    g=np.stack(g,axis=1)
    return (g@g.transpose(0,2,1)).sum(0),np.array(tr).sum(1)*.5,-np.einsum('nki,ni->k',g,u)

def fit(pool):
    rows=[]
    for s in dev:
        gram,tr,score=[np.sum(v,axis=0)/9600 for v in zip(*pool.map(chunk,[(s,i) for i in range(0,9600,400)]))]
        rows.append((gram,tr,score))
    G,b,c=[np.mean(col,axis=0) for col in zip(*rows)]
    p=par[:6]
    q=np.linalg.solve(G,b)*tau/L**2
    q2=np.linalg.solve(G,c)*tau/L**2
    def compare(y):
        return [y.tolist(),float(np.sqrt(y@G@y/(p@G@p))),float(y@G@p/np.sqrt((y@G@y)*(p@G@p))),float(bound(np.r_[y,np.zeros(6)]))]
    report=dict(learned=compare(p),score=compare(q2),stein=compare(q),
                inferred_time=L**2*(p@G@p)/(p@b),alignment_time=L**2*(p@G@p)/(p@c),
                G=G.tolist(),trace=b.tolist(),target=c.tolist())
    for k in list(report)[:5]:print(k,report[k],flush=True)
    (out/'projection.json').write_text(json.dumps(report,indent=2))
    return G,b,c
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:fit(pool)
