import numpy as np
exec(open('rdm.py').read().split('for L,bc,U in')[0])
ev,W=np.linalg.eigh(Hp + 0.5*np.diag(delta))
print('delta', delta)
print('Hp eigenvalues', np.round(np.linalg.eigvalsh(Hp),4))
print('Hp+delta/2 eigenvalues', np.round(ev,4))
print('min', ev[0])
# most negative vector
k=np.argmin(ev)
vec=W[:,k]
print('neg vector', {lab[states2[q][0]]+lab[states2[q][1]]: round(float(vec[q]),3) for q in range(16) if abs(vec[q])>0.05})
