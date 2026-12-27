import numpy as np
from flux4 import system
N,b,A,y,col = system((1,1,1), np.pi/2, np.pi/2)
# left nullspace of A
U,S,Vt = np.linalg.svd(A, full_matrices=True)
# A is faces x bonds
rank = np.sum(S>1e-8)
left = U[:, rank:]
print('left dim', left.shape[1])
# y projected
proj = left.T @ y
print('left^T y / (pi/2)', np.round(proj/(np.pi/2), 4))
# Can we add 2 pi integers to y to make it consistent? too many
# Check staggered
N,b,A,y,col = system((1,1,1), np.pi/2, -np.pi/2)
U,S,Vt = np.linalg.svd(A, full_matrices=True)
rank=np.sum(S>1e-8)
left=U[:,rank:]
print('stagger left^T y /(pi/2)', np.round((left.T@y)/(np.pi/2),4))
