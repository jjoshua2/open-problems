"""Numeric plot points. The all-U proof does not use a sampled curve."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigvalsh
from sectors import reduced
import csv
if __name__=='__main__':
    blocks=reduced()
    with open('branches.csv','w') as f:
        w=csv.writer(f);w.writerow(['U','A','Z','Z_minus_A'])
        for u in np.arange(0.,10.001,0.025):
            def energy(key):
                a,c,g=blocks[key]
                return eigvalsh(a.astype(float)+u/9*c.astype(float),g.astype(float))[0]
            a=energy('A');z=energy('Z')
            w.writerow([u,a,z,z-a])
