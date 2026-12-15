# SPDX-License-Identifier: Apache-2.0
"""Nested ablation. Refit a scalar multiple of the frozen displacement at equal depth."""
from next_order import *
def run_repeat():
    z=np.load(folder/'response.npz')
    a,h,v=[z[k] for k in 'ahv']
    t=np.zeros((len(a),len(a)-5))
    t[:-6,:-1]=np.eye(len(a)-6)
    prior=np.array(json.loads(Path('coupled/compressed.json').read_text())['p'])[:6]
    t[-6:,-1]=prior
    m=h+.05*np.diag(np.maximum(.01,h.diagonal()))+2*v
    b=np.linalg.solve(t.T@m@t,-t.T@a)
    p=np.r_[prior*b[-1],np.zeros(6)]
    print('scale',b[-1],'bound',bound(p)/2,flush=True)
    assert bound(p)/2<.8
    V=np.zeros((27,7));V[:6,:6]=np.eye(6)
    i,j=np.triu_indices(6)
    V[6:,6]=p[i]*p[j]*np.where(i==j,1,2)
    # Compare reuse of the old amplitude with and without a new ratio of pair and square.
    old=json.loads(Path('coupled/compressed.json').read_text())['pars']['motion']
    W=V.copy()
    W[:,0]=V[:,:6]@np.array(old['a'][:6])
    W[:,-1]=V[:,-1]*old['weight']/b[-1]**2
    R=W[:,[0,-1]]
    train=[]
    with ProcessPoolExecutor(6) as pool:
        for s in seeds[:2]+new+[645181,645182]:
            l,F,e,H,Q=map(np.concatenate,zip(*pool.map(chunk,[(s,i,p) for i in range(0,9600,1200)])))
            if s in seeds[:2]:
                train.append((l,F,e,H,Q))
                if len(train)==2:
                    def solve(U):
                        data=[(l,F@U,e,H@U,U.T@(Q@U)) for l,F,e,H,Q in train]
                        return U@opt(data,.01)
                    a=solve(V)
                    arms=dict(tied=a,amplitude=solve(R),single=solve(R.sum(1,keepdims=True)),bare=0*a,
                              linear=R.sum(1)*b[-1],reuse=R@np.array([b[-1],b[-1]**2]))
                    (folder/'arms.json').write_text(json.dumps({k:c.tolist() for k,c in arms.items()},indent=2))
                    (folder/'repeat.json').write_text(json.dumps(dict(p=p.tolist(),a=a.tolist(),scale=b[-1],bound=bound(p)/2),indent=2))
                continue
            series={k:objective(c,(l,F,e,H,Q),False).reshape(24,400,2) for k,c in arms.items()}
            r=series['tied']
            base=np.load(folder/f'obs{s}.npz')['base']
            target=np.load(folder/f'next{s}.npz')['compact']
            print(s,pair(r,base),pair(target,r),flush=True)
            np.savez_compressed(folder/f'repeat{s}.npz',**series)
if __name__=='__main__':run_repeat()
