import sys; sys.path.insert(0,'/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify import continuum as cn
import numpy as np
c = cn.make_cell(3,'bcc',27,0,30)
B=c.B; print('B',B)
m = cn._grid(3,3); k=m@B; k2=(k**2).sum(1); o=np.argsort(k2,kind='stable')
for i in o[:60]: print(m[i], np.round(k[i],4), round(k2[i]/k2[o[1]],4))
ku,kd,op=cn.occupied_k(c)
print('occupied last 10'); [print(np.round(q,4), round((q**2).sum()/ (ku[1]**2).sum(),4)) for q in ku[13:]]
print(cn.hf_energy(c))
