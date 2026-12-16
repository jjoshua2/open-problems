# SPDX-License-Identifier: Apache-2.0
"""Reconstruct both absolute sampling targets and their comparison arms."""
from laws import *
out=Path('balance')
seeds=[648011,648012,648113,648114]

def job(args):
    s,i=args
    with np.load(out/f'phys{s}.npz') as d:
        row=tuple(d[k][i:i+400] for k in ['x','u','v','e','w','log'])
    result={'base':np.column_stack([row[5],row[3]])}
    for n,z in metrics(row,keep=(5,8)):
        for key,a in methods(n).items():
            if key in ('repeat','wide','smooth','bare'):
                result[key+str(n)]=evaluate_batch(z,a)
    return result

def evaluate_batch(z,a):
    log=z[:,0]+z[:,2:14]@a
    E=z[:,1]+z[:,14:26]@a+z[:,26:]@np.outer(a,a).ravel()
    return np.column_stack([log,E])

if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        for s in ([648221,648222] if '--eight' in sys.argv else seeds):
            while not (out/f'phys{s}.npz').exists():time.sleep(2)
            time.sleep(1)
            batches=list(pool.map(job,[(s,i) for i in range(0,9600,400)]))
            data={k:np.concatenate([b[k] for b in batches]).reshape(24,400,2) for k in batches[0]}
            y=data['wide5'][:,:,0]
            err=y if s in seeds[:2] else np.logaddexp(data['base'][:,:,0],y+10.295)
            if s>648200:err=np.logaddexp(data['base'][:,:,0],data['wide8'][:,:,0]+16.26)
            print(s,abs(err).max(),data['wide5'][:,:,1].mean(),flush=True)
            assert abs(err).max()<1.e-9 and all(np.isfinite(y).all() for y in data.values())
            np.savez_compressed(out/f'arms{s}.npz',**data)
