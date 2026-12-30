"""Source-only spectral compression of the two right-canonical singlet states."""
import sys
import numpy as np
from spin_check import load


def compress(state,budget):
    # Each incoming spin block is unpolarized. Summing over its magnetic labels
    # leaves a reduced density block for each outgoing spin. Keep whole multiplets.
    carry = {0:np.eye(1)}
    result = []
    for i, site in enumerate(state):
        grouped = {}
        for (l,r),matrix in sorted(site.items()):
            if l in carry:
                grouped.setdefault(r,[]).append((l,carry[l]@matrix))
        if i==len(state)-1:
            result.append({(l,r):z for r,group in grouped.items() for l,z in group})
            break
        sv = {r:np.linalg.svd(np.vstack([x for _,x in group]),full_matrices=False)
              for r,group in grouped.items()}
        order = sorted([(s,r,j) for r,(_,values,_) in sv.items() for j,s in enumerate(values)],
                       key=lambda x:(-x[0],x[1],x[2]))
        keep = {}
        for s,r,j in order[:budget]:
            if s > 1.e-14:
                keep[r] = j+1
        site2,carry = {},{}
        for r,k in keep.items():
            u,s,v = sv[r]
            carry[r] = s[:k,None]*v[:k]
            start = 0
            for l,z in grouped[r]:
                site2[l,r] = u[start:start+len(z),:k]
                start += len(z)
        result.append(site2)
    # An entire outgoing sector may lose its continuations on the next cut.
    # Remove these zero-amplitude paths so adjacent sector lists agree.
    allowed = {0}
    for i in reversed(range(len(result))):
        result[i] = {k:v for k,v in result[i].items() if k[1] in allowed}
        allowed = {k[0] for k in result[i]}
    assert allowed == {0}
    return result


if __name__=='__main__':
    path, dim, out = sys.argv[1:]
    records, data = [],[]
    for z, psi in enumerate(load(path)):
        for i,site in enumerate(compress(psi,int(dim))):
            for (l,r),mat in sorted(site.items()):
                records.append([z,i,l,r,*mat.shape])
                data.append(mat.ravel())
    np.savez_compressed(out,idx=np.asarray(records,dtype=np.int32),val=np.concatenate(data))
