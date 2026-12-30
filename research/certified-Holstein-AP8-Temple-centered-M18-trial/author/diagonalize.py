import numpy as np
from scipy.linalg import eigh_tridiagonal
z=np.loadtxt('tridiagonal.txt')
assert z.shape==(120,2)
v,u=eigh_tridiagonal(z[:,0],z[:-1,1],select='i',select_range=(0,0))
if u[0,0]<0:u*=-1
np.savetxt('coefficients.txt',u[:,0],fmt='%.17g')
