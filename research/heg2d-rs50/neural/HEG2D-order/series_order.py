# SPDX-License-Identifier: Apache-2.0
"""Deposit chain-level observables and amplitude series for low-cost replay."""
from star_order import *
from fit_order import read
def summarize(x):
    rho=np.vstack([project(t) for t in np.array_split(x,80)])
    S=abs(rho)**2
    orbit=np.stack([S[:,np.all(orbits==k,axis=1)].mean(1) for k in keys],1)
    def powers(q):
        ids=[np.where(np.all(waves==r,1)|np.all(waves==-r,1))[0][0] for r in q.reshape(-1,2)]
        return S[:,ids].reshape(len(x),len(q),-1)
    t,u=map(powers,stars())
    mean=t.mean(2)
    vals=np.c_[mean.mean(1),mean.max(1),u.mean(2).max(1),t[:,:,1].max(1),t.min(2).max(1)]
    return orbit.reshape(24,400,-1),vals.reshape(24,400,-1)
def run():
    info=json.loads((root/'fit.json').read_text())
    for s in [644813,644814,644815]+new:
        if s in new:
            while not (root/f'path{s}.npz').exists() or not (root/f'star{s}.npz').exists():time.sleep(1)
            z=np.load(root/f'phys{s}.npz')
            x=z['x']
            d={'base':np.c_[z['log'],z['e']].reshape(24,400,2)}
            assert abs(z['log']).max()<1.e-9
            for tag,params in info.items():
                data=read(tag,s)
                for name,a in params.items():d[tag+'_'+name]=eval_at(np.array(a),data)
            np.savez_compressed(root/f'obs{s}.npz',**d)
        else:x=np.load(root/f'xtal{s}.npz')['x'].reshape(-1,26,2)
        orbit,vals=summarize(x)
        np.savez_compressed(root/f'peaks{s}.npz',S=orbit,values=vals,keys=keys)
        print(s,vals.mean((0,1)).round(3),flush=True)
if __name__=='__main__':run()
