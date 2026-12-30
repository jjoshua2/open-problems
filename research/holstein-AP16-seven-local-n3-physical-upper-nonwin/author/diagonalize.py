import numpy as np
from scipy.linalg import eigh_tridiagonal
a,b=np.loadtxt('tridiagonal.txt').T
e,v=eigh_tridiagonal(a,b[:-1],select='i',select_range=(0,0)); x=v[:,0]
if x[np.flatnonzero(x)[0]]<0:x=-x
np.savetxt('coefficients.txt',x,fmt='%.17g')
print('numeric Ritz A/800:',e[0]/800)
