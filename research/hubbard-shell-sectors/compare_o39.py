"""Post-hoc comparison with two archived O-39 controls, one open and one closed shell."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from compress import manifold
from models import Model,Graph,gutz
from manifold import shell_bench
from paths import path_vectors,resolved,base,project,subset
from controls import krylov,energy
from pathlib import Path
import numpy as np
import csv

def compare():
    rows=[]
    for s in [Graph(3,3,'PP',4),Graph(4,3,'PP',5)]:
        m=Model(s);H=m.H(8)
        phi,gap=m.slater()
        p,g=gutz(H,m.d,phi)
        q=krylov(H,p,4)
        if gap>1e-8:
            B=path_vectors(m,p); names=list(B)
            X=np.column_stack([B[n] for n in names])
            del B
            G,A,V=project(H,X)
            del X
            split=subset(base,names,G,A,V)[0]
            path=subset(resolved,names,G,A,V)[0]
            b={'sK2':energy(H,q[:,:3]),'sSplit':split,'sPath':path,'sK4':energy(H,q),'ndets':1}
        else:b=shell_bench(m,manifold(m),8,g)
        row=dict(graph=s.label(),U=8,g=g,free_gap=gap,nproducts=b['ndets'],
                 host=(p@(H@p))/m.N,singleK2=energy(H,q[:,:3])/m.N,
                 **{k:b[k]/m.N for k in ['sK2','sSplit','sPath','sK4']})
        print(row,flush=True)
        rows.append(row)
    with open('o39_comparison.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
if __name__=='__main__':compare()
