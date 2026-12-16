# SPDX-License-Identifier: Apache-2.0
"""Transport standardized residual forces, without using target energy labels."""
from adjust_plan import *
terms=['flow','quartic','imbalance']
amps=np.array([.3125,.25,.25])
def law(K,r):
    R,_=residual(K,list(range(width)),[labels.index(i) for i in terms])
    M=R.T@K@R
    S=np.sqrt(np.diag(M))
    U=R/S
    C=U.T@K@U
    f=amps*np.sqrt(50/r)
    return U,C,f
def changes(K,r):
    U,C,f=law(K,r)
    for i in range(1,4):
        v=np.linalg.solve(C[:i,:i],f[:i])
        yield -U[:,:i]@v,f[:i]@v
