import numpy as np, struct
N=69; RS=10.0; L=np.sqrt(N*np.pi)*RS
def theta_from_npz(path):
    z=np.load(path)
    th=np.concatenate([z['u_par'],z['eta_par'],z['p'],z['c3']])
    cap=float(z['tcap']) if 'tcap' in z.files else 1e30
    return th,cap
def write_params(path,th,cap):
    with open(path,'w') as f:
        f.write(' '.join(repr(float(v)) for v in th)+f' {float(cap)!r}\n')
def read_X(path):
    with open(path,'rb') as f:
        hdr=np.fromfile(f,dtype=np.int64,count=3)
        X=np.fromfile(f,dtype=np.float64,count=hdr[0]*hdr[1]*138).reshape(hdr[0],hdr[1],138)
        la=np.fromfile(f,dtype=np.float64,count=hdr[0]*hdr[1])
        acc=np.fromfile(f,dtype=np.float64,count=hdr[0])
    return X,la,acc
def write_X(path,X):
    X=np.asarray(X,float)
    if X.ndim==2: X=X[None,:,:]
    with open(path,'wb') as f:
        np.array([X.shape[0],X.shape[1],138],dtype=np.int64).tofile(f)
        X.tofile(f)
def read_eval(path):
    with open(path,'rb') as f:
        hdr=np.fromfile(f,dtype=np.int64,count=2)
        return np.fromfile(f,dtype=np.float64,count=hdr[0]*hdr[1]).reshape(hdr[0],hdr[1])
