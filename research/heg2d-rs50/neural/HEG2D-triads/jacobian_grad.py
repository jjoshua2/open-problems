# SPDX-License-Identifier: Apache-2.0
import numpy as np
from spin_flow import k,mask,counts,norm,spin,N
def log_grad(x,t,inverse):
    kkt=(k[:,:,None]*k[:,None,:]).reshape(-1,4)*(mask@(t/counts)/norm/N)[:,None]
    blocks=inverse.reshape(len(x),N,2,N,2).transpose(0,1,3,2,4).reshape(len(x),N,N,4)
    r=np.arange(N)
    diag=blocks[:,r,r]
    p=(diag[:,:,None]+diag[:,None,:]-2*blocks)@kkt.T
    a=x@k.T
    z=np.exp(1j*a)*spin[:,None]
    return -(((p*z[:,None,:,:].conj()).sum(2)*z).imag@k).reshape(-1,52)
