import numpy as np
from scipy.linalg import eigh_tridiagonal
z=np.loadtxt('tridiagonal.txt');assert z.shape==(160,2)
e,v=eigh_tridiagonal(z[:,0],z[:-1,1],select='i',select_range=(0,0))
x=v[:,0];nz=np.flatnonzero(x);assert len(nz)
if x[nz[0]]<0:x=-x
np.savetxt('coefficients.txt',x,fmt='%.17g')
print('sole numerical Ritz proposal A/4',float(e[0])/4)
