# SPDX-License-Identifier: Apache-2.0
from push_order import *
import push_coupled as old
import prepare_flow as prep
import cache_coupled as cache
import tensor_order as tensor
import time
def raw(s):return folder/f'{s}.npz'
def do(s):
    prep.folder=folder
    prep.newseeds=[s];prep.raw=raw
    prep.prepare(s)
    cache.root=folder;cache.test=[s]
    old.here=folder;old.confirm=[s]
    with ProcessPoolExecutor(6) as pool:
        z=map(np.concatenate,zip(*pool.map(cache.part,[(s,i) for i in range(0,9600,1200)])))
        np.savez(folder/f'base{s}.npz',**dict(zip(['x','u','v','e','w','log'],z)))
    old.run([s])
    with ProcessPoolExecutor(6) as pool:
        row=tuple(map(np.concatenate,zip(*pool.map(job,[(s,i) for i in range(0,9600,1200)]))))
        assert abs(row[5]).max()<1.e-9
        print(s,abs(row[5]).max(),row[3].mean(),row[3].std(),flush=True)
        np.savez(folder/f'phys{s}.npz',**dict(zip(['x','u','v','e','w','log'],row)))
        F,H,Q=map(np.concatenate,zip(*pool.map(tensor.part,[(s,i) for i in range(0,9600,1200)])))
        np.savez(folder/f'tensor{s}.npz',F=F,H=H,Q=Q,e=row[3],l=row[5])
    tensor.prep(s)
if __name__=='__main__':
    for s in map(int,sys.argv[1:]):
        while not raw(s).exists():time.sleep(2)
        time.sleep(1)
        do(s)
