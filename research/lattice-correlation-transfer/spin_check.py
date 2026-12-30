"""Independent contraction using NumPy and spin-1/2 Clebsch-Gordan coefficients.

Read right-canonical singlet tensors exported by export.py. All labels are 2j, 2m.
No block2 dependency, projected Hamiltonians, DMRG or fitting.
"""
import json
import math
from pathlib import Path
import sys
import time
import numpy as np


def load(path):
    with np.load(path, allow_pickle=False) as f:
        idx, val = f['idx'], f['val'].astype(np.float64)
    n = int(idx[:,1].max())+1
    states = [[{} for _ in range(n)] for _ in range(2)]
    pos = 0
    for z,i,l,r,a,b in idx.tolist():
        assert (l,r) not in states[z][i] and abs(l-r)==1
        states[z][i][l,r] = val[pos:pos+a*b].reshape(a,b)
        pos += a*b
    assert pos==len(val)
    for psi in states:
        prev = {0:1}
        for site in psi:
            assert {l for l,r in site}==set(prev)
            following = {}
            for (l,r),v in site.items():
                assert prev[l]==v.shape[0]
                assert following.setdefault(r,v.shape[1])==v.shape[1]
            prev = following
        assert prev=={0:1}
    return states


def magnetic(site):
    # Couple right block j=r/2 and local spin 1/2 to left block l/2.
    # Clebsch-Gordan phase for the opposite coupling order is global for a singlet.
    left = {l:v.shape[0] for (l,r),v in site.items()}
    right = {r:v.shape[1] for (l,r),v in site.items()}
    def dims(states,m):
        p,indices = 0,{}
        for j,size in sorted(states.items()):
            if j>=abs(m):
                indices[j] = slice(p,p+size)
                p += size
        return indices,p
    out = {}
    for m in range(-max(left),max(left)+1,2):
        row,h = dims(left,m)
        for s in (-1,1):
            mr = m-s
            col,w = dims(right,mr)
            if w==0:
                continue
            mat = np.zeros((h,w))
            for (l,r),v in site.items():
                if l not in row or r not in col:
                    continue
                c = (math.sqrt((r+s*mr+2)/(2*r+2)) if l==r+1
                     else -s*math.sqrt((r-s*mr)/(2*r+2)))
                mat[row[l],col[r]] = c*v
            out[m,s] = mat
    return out


def contract(a,b):
    # Contract identity, previous two spins, first two spins and both sums in one pass.
    msg = {0:np.array([1.,0.,0.,0.,0.,0.,0.])[:,None,None]}
    n = len(a)
    for i in range(n):
        A = magnetic(a[i])
        B = A if a is b else magnetic(b[i])
        new = {}
        for (m,s),x in A.items():
            if (m,s) not in B or m not in msg:
                continue
            y = B[m,s]
            q = x.T @ msg[m] @ y
            z = np.empty_like(q)
            z[0] = q[0]
            z[1] = s*q[0]
            z[2] = q[1]
            z[3] = s*q[0] if i==0 else q[3]
            z[4] = s*q[0] if i==1 else q[4]
            z[5] = q[5]+s*q[1]
            z[6] = q[6]+s*q[2]
            if i==n-2:
                z[6] += s*q[3]
            if i==n-1:
                z[5] += s*q[3]
                z[6] += s*q[4]
            if m-s in new:
                new[m-s] += z
            else:
                new[m-s] = z
        msg = new
    assert set(msg)=={0} and msg[0].shape==(7,1,1)
    # Singlet matrix elements of S_i.S_j equal three times those of Szi.Szj.
    return msg[0][[0,5,6],0,0] * np.array([1.,.75/n,.75/n])


def evaluate(path,t,w):
    start = time.process_time()
    a,b = load(path)
    ll,lr,rr = contract(a,a),contract(a,b),contract(b,b)
    v = np.array([(1-w)/math.sqrt(ll[0]), math.copysign(w,lr[0])/math.sqrt(rr[0])])
    z = v[0]**2*ll+2*v.prod()*lr+v[1]**2*rr
    return dict(file=Path(path).name, n=len(a), coupling=t, weight=w, ll=ll.tolist(),
                lr=lr.tolist(), rr=rr.tolist(), norm=z[0], energy=(z[1]+t*z[2])/z[0],
                cpu=time.process_time()-start)


if __name__=='__main__':
    print(json.dumps(evaluate(sys.argv[1],float(sys.argv[2]),float(sys.argv[3]))))
