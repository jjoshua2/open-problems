import numpy as np,json,hashlib,gzip,base64
from pathlib import Path
p=Path('qmbl_pyrochlore_even_frozen');w=json.load(open(p/'selected_integer.json'));a=np.load(p/'localF_mats.npz');z=np.load('qmbl_pyrochlore_even_transfer/evenF3x2_s0.npz')
keys=[(int(k),t,int(r))for k,t,r in a['keys']];assert [list(k)for k in keys]==w['keys']
L=z['L'];norms=a['norms'];m=np.array([1 if t=='P'else -1 if t=='M'else 0 for k,t,r in keys]);q=w['q']
for k,t in enumerate(w['tensors']):
    A=z[f'A{k}'];B=np.tensordot(A,(L/norms[:,None]).T,axes=(1,0)).transpose(0,2,1)
    mask=np.array(q[k])[:,None,None]+m[None,:,None]==np.array(q[k+1])[None,None,:]
    B=np.where(mask,B,0);B/=np.max(np.abs(B));V=np.rint(B*2**20).astype('<i4')
    raw=V.tobytes(order='C');assert hashlib.sha256(raw).hexdigest()==t['sha256']
print('independent numeric→selected integer freeze all24 raw tensor hashes match')
