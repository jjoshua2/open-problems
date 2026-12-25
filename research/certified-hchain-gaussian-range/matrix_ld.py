import numpy as np
from ival_ld import I,D,U
def miderr(x):
 m=x.mid();e=U(np.maximum(m-x.l,x.h-m));return m,e
def mm(A,B):
 # interval matrix product via midpoint and standard IEEE dot-product gamma bound
 a,ae=miderr(A);b,be=miderr(B);n=a.shape[1];g=4*n*np.finfo(np.longdouble).eps
 v=a@b
 # error calculations positive; conservatively inflate each matmul and sum
 e=(abs(a)@be+ae@abs(b)+ae@be+g*(abs(a)@abs(b)))*(1+4*g)+1e-250
 return I(D(v-U(e)),U(v+U(e)))
def trans(A):return I(A.l.T,A.h.T)
