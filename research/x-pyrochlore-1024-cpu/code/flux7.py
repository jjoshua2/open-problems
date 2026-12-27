import numpy as np
from flux4 import system
from scipy.linalg import null_space
for name,fu,fd in [('uniform',np.pi/2,np.pi/2),('staggered',np.pi/2,-np.pi/2)]:
    N,b,A,y,col = system((1,1,1), fu, fd)
    ln = null_space(A.T)
    print(name, 'dim', ln.shape[1])
    # try to rationalize
    for k in range(ln.shape[1]):
        v = ln[:,k]
        v = v/np.max(np.abs(v))
        print(' ', np.round(v,3), 'dot y', round(float(v@y),4))
