import numpy as np
N=113; RS=75.0; L=np.sqrt(N*np.pi)*RS
def write_params(path,th,cap):
    open(path,'w').write(' '.join(repr(float(v)) for v in th)+f' {cap!r}\n')
def read_X(path):
    with open(path,'rb') as f:
        hdr=np.fromfile(f,dtype=np.int64,count=3)
        X=np.fromfile(f,dtype=np.float64,count=hdr[0]*hdr[1]*226).reshape(hdr[0],hdr[1],226)
        la=np.fromfile(f,dtype=np.float64,count=hdr[0]*hdr[1]); acc=np.fromfile(f,dtype=np.float64,count=hdr[0])
    return X,la,acc
def write_X(path,X):
    X=np.asarray(X,float)
    if X.ndim==2: X=X[None,:,:]
    with open(path,'wb') as f:
        np.array([X.shape[0],X.shape[1],226],dtype=np.int64).tofile(f); X.tofile(f)
def read_eval(path):
    with open(path,'rb') as f:
        hdr=np.fromfile(f,dtype=np.int64,count=2)
        return np.fromfile(f,dtype=np.float64,count=hdr[0]*hdr[1]).reshape(hdr[0],hdr[1])
