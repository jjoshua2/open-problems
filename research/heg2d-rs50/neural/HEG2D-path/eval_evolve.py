# SPDX-License-Identifier: Apache-2.0
from evolve import *
from replay_signed import contrast,split,stats
def prior(t):
    s,i=t
    row=block(loadrow(s),slice(i,i+1200))
    y=parts(row,lambda r:advance(r,base),100)
    return np.c_[y[5],y[3]]
def baseline(pool,seeds):
    jobs=pool.map(prior,[(s,i) for s in seeds for i in range(0,9600,1200)])
    for s,z in zip(seeds,batches(pool,seeds,plan([1],[3]))):
        y=objective(np.array([alpha]),z,False)
        q=np.concatenate([next(jobs) for _ in range(8)])
        row=loadrow(s)
        d=dict(previous=q,tuned=y,base=np.c_[row[5],row[3]])
        x=np.load(out/f'{s}.npz')['extra']
        for k,v in d.items():
            d[k]=v.reshape(24,400,2)
            d[k][:,:,0]-=x
        if s in direct[:2]:
            print('max log weight diff',abs(d['tuned'][:,:,0]).max())
            np.testing.assert_allclose(d['tuned'][:,:,0],0,atol=1.e-10)
        np.savez_compressed(out/f'prior{s}.npz',**d)
        print(s,contrast(d,dict(tuned=1)),split(d['tuned'][:,:,1]),pair(d['tuned'],d['previous']),pair(d['tuned'],d['base']),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(6) as pool:baseline(pool,direct[:2])
