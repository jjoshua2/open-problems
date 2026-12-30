import numpy as np, scipy.linalg as la
ab=np.fromfile('ab.bin',dtype='<f8').reshape(160,2)
# fixed 160x160 complete tridiagonal; one lowest Ritz vector, no sweep.
w,v=la.eigh_tridiagonal(ab[:,0],ab[:-1,1],select='i',select_range=(0,0),check_finite=True)
c=v[:,0]
if c[0]<0:c=-c
assert np.isfinite(c).all()
c.astype('<f8').tofile('ritz.bin')
print('sole tridiagonal Ritz attr',repr(float(w[0])),'rep',repr(float(w[0]+48)),'last Ritz residual diagnostic',repr(float(abs(ab[-1,1]*c[-1]))))
