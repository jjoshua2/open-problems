# SPDX-License-Identifier: Apache-2.0
"""Independent short-range layer after previous 13-parameter compact model."""
from layer_order import getphys,folder,seeds
from finite_coupled import *
from star_order import new
import time
def plan_order():
    z=np.load(folder/'response.npz');a,h,v=[z[k] for k in 'ahv']
    t=np.linalg.solve(h+.05*np.diag(np.maximum(.01,h.diagonal()))+2*v,-a)
    p=np.r_[t[-6:],np.zeros(6)]
    assert bound(p)/2<.8
    return p
def chunk(t):
    s,i,p=t
    row=block(getphys(s),slice(i,i+1200))
    return parts(row,lambda r:integrate(r,p,2,'charge'),40)
def run():
    p=plan_order()
    zs=[]
    with ProcessPoolExecutor(6) as pool:
        for s in seeds[:2]+new:
            while not (folder/f'phys{s}.npz').exists():time.sleep(2)
            z=tuple(map(np.concatenate,zip(*pool.map(chunk,[(s,i,p) for i in range(0,9600,1200)]))))
            if s in seeds[:2]:
                zs.append(z)
                if len(zs)==2:
                    d={}
                    for tag,reg in [('full',.01),('light',.001)]:
                        d[tag]=opt(zs,reg)
                    zpair=[(l,F[:,:6],e,H[:,:6],Q[:,:6,:6]) for l,F,e,H,Q in zs]
                    d['pair']=np.r_[opt(zpair,.01),np.zeros(21)]
                    vec=np.zeros((27,7));vec[:6,:6]=np.eye(6)
                    i,j=np.triu_indices(6)
                    vec[6:,6]=p[i]*p[j]*np.where(i==j,1,2)
                    zsquare=[(l,F@vec,e,H@vec,vec.T@(Q@vec)) for l,F,e,H,Q in zs]
                    d['compact']=vec@opt(zsquare,.01)
                    (folder/'next.json').write_text(json.dumps(dict(p=p.tolist(),n=2,bound=bound(p)/2,params={k:r.tolist() for k,r in d.items()}),indent=2))
                print('train',s,flush=True)
                continue
            row=getphys(s)
            ref=np.c_[row[5],row[3]].reshape(24,400,2)
            values={k:objective(b,z,False).reshape(24,400,2) for k,b in d.items()}
            print(s,[(k,*np.round(pair(r,ref),3).tolist(),round(float(stats(r)[3]),3)) for k,r in values.items()],flush=True)
            np.savez_compressed(folder/f'next{s}.npz',**values)
if __name__=='__main__':run()
