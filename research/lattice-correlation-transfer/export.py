"""Read two spin singlets saved by donors.py --save. No fitting or energy calculation."""
import sys
from pathlib import Path
import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from pyblock2.algebra.io import MPSTools


def export(scratch,n,outfile):
    drv = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=300_000_000)
    drv.initialize_system(n_sites=n, n_elec=0, spin=0, heis_twos=1)
    records, data = [], []
    for z, tag in enumerate(['LEFTDNR','RIGHTDNR']):
        m = drv.load_mps(tag)
        assert m.center==0
        m, _ = drv.adjust_mps(m,dot=1)
        assert m.center==0 and m.dot==1
        for i,t in enumerate(MPSTools.from_block2(m).tensors):
            for block in t.blocks:
                q = [x.twos for x in block.q_labels]
                shape = list(block.reduced.shape)
                if i==0:
                    q.insert(0,0)
                    shape.insert(0,1)
                if i==n-1:
                    q.append(0)
                    shape.append(1)
                l,s,r = q
                a,k,b = shape
                assert s==k==1 and abs(l-r)==1
                records.append([z,i,l,r,a,b])
                data.append(block.reduced.reshape(-1).copy())
    np.savez_compressed(outfile,idx=np.array(records,dtype=np.int32),val=np.concatenate(data))
    print(outfile, len(records), sum(x.size for x in data), Path(outfile).stat().st_size)


if __name__=='__main__':
    export(sys.argv[1], int(sys.argv[2]), sys.argv[3])
