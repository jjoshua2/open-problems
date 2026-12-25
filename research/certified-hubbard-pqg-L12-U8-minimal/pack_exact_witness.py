"""Lossless representation of all dyadically quantized values used by exact_finite.py."""
import numpy as np
from pathlib import Path
import sys
Q=1<<44
def q(x):
 v=np.rint(x*Q);assert np.max(abs(v))<2**53
 return v.astype(np.int64)
def pack(source,target):
 w=np.load(source,allow_pickle=False);X=q(w["X"])
 assert np.array_equal(X,X.swapaxes(1,2));i,j=np.triu_indices(X.shape[1])
 a={"X_upper":X[:,i,j],"X_size":np.array(X.shape[1]),"mu":q(w["mu"])}
 for k in range(4):
  a[f"FR{k}"]=q(w[f"F{k}"].real);a[f"FI{k}"]=q(w[f"F{k}"].imag)
 np.savez_compressed(target,**a)
def unpack(source,target):
 w=np.load(source,allow_pickle=False);d=int(w["X_size"]);i,j=np.triu_indices(d);u=w["X_upper"]
 X=np.zeros((u.shape[0],d,d),dtype=np.int64);X[:,i,j]=u;X[:,j,i]=u
 a={"X":X.astype(np.float64)/Q,"mu":w["mu"].astype(np.float64)/Q}
 for k in range(4):a[f"F{k}"]=(w[f"FR{k}"].astype(float)+1j*w[f"FI{k}"].astype(float))/Q
 np.savez_compressed(target,**a)
if __name__=="__main__":
 globals()[sys.argv[1]](*sys.argv[2:])
