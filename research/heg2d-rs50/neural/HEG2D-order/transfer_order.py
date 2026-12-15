# SPDX-License-Identifier: Apache-2.0
"""Frozen step rule on four historical split draws, exploratory only."""
from next_order import *
def transfer():
    p=np.asarray(json.loads((folder/'repeat.json').read_text())['p'])
    arms=json.loads((folder/'arms.json').read_text())
    with ProcessPoolExecutor(6) as pool:
        for s in seeds[2:]:
            z=tuple(map(np.concatenate,zip(*pool.map(chunk,[(s,i,p) for i in range(0,9600,1200)]))))
            row=getphys(s)
            vals={k:objective(np.asarray(a),z,False).reshape(24,400,2) for k,a in arms.items()}
            vals['base']=np.c_[row[5],row[3]].reshape(24,400,2)
            print(s,pair(vals['linear'],vals['reuse']),stats(vals['linear'])[3],flush=True)
            np.savez_compressed(folder/f'transfer{s}.npz',**vals)
if __name__=='__main__':transfer()
