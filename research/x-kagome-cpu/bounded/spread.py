import numpy as np
z=np.load('../prior/second/host20.npz')
print(z.files)
for k in z.files:
    print(k, z[k].shape)
