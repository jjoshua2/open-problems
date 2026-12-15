# SPDX-License-Identifier: Apache-2.0
"""Test frozen angular and displacement contrasts after twice the original burn."""
from next_order import *
from series_order import summarize
from tensor_order import data,eval_at
def run_hold():
    d=json.loads((folder/'next.json').read_text())
    p=np.asarray(d['p'])
    a=json.loads((folder/'fit.json').read_text())['tensor']
    with ProcessPoolExecutor(6) as pool:
        for s in [645181,645182]:
            while not (folder/f'wave{s}.npz').exists():time.sleep(1)
            row=getphys(s)
            z=tuple(map(np.concatenate,zip(*pool.map(chunk,[(s,i,p) for i in range(0,9600,1200)]))))
            values={k:objective(np.asarray(b),z,False).reshape(24,400,2) for k,b in d['params'].items()}
            ref=np.c_[row[5],row[3]].reshape(24,400,2)
            print(s,[(k,*np.round(pair(r,ref),3).tolist()) for k,r in values.items()],flush=True)
            np.savez_compressed(folder/f'next{s}.npz',**values)
            x=data(s)
            d2={'tensor_'+k:eval_at(np.array(b),x) for k,b in a.items()}
            np.savez_compressed(folder/f'obs{s}.npz',base=ref,**d2)
            orbit,vals=summarize(row[0])
            np.savez_compressed(folder/f'peaks{s}.npz',S=orbit,values=vals,keys=keys)
if __name__=='__main__':
    from peaks_order import keys
    run_hold()
