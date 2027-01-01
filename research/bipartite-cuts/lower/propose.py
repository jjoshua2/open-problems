"""Optional proposal for the positive integers, independent checks use patch.txt."""
import numpy as np
from scipy.sparse.linalg import eigsh
exec(open("search.py").read().split("score([1.")[0])
weights=[53,86,523,1000]
m=sum(a*w for a,w in zip(parts,weights))
(E,),vec=eigsh(m,which="SA",k=1,tol=0,v0=v)
q=[int(round(abs(x)*10**16)) for x in vec[:,0]]
h=[sum(int(z)*q[j] for z,j in zip(m.data[s:t],m.indices[s:t])) for s,t in zip(m.indptr,m.indptr[1:])]
l=min(a*10**10//b for a,b in zip(h,q))
with open("patch.txt","w") as f:
    print(*weights,l,file=f)
    for a in q:
        print(a,file=f)
print(E,l,min(q),max(q),l/(4*10**10*(np.array(weights)@[4,2,4,2])))
