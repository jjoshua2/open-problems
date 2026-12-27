import numpy as np
z=np.load('meas3/dbg_qw.npz'); E=z['E']; Q=z['Q']
def est(E,Q):
    e=E.ravel(); q=Q.ravel(); E0=e.mean(); d=q-e**2
    A=((e-E0)**2).mean(); b=((e-E0)**3).mean()+((e-E0)*d).mean()
    s=np.sqrt(A); M=np.array([[E0,s],[s,E0+b/A]]); ev=np.linalg.eigvalsh(M)
    return E0,A,b,ev[0]
base=est(E,Q); C=E.shape[1]; R=[]
for c in range(C):
    m=np.ones(C,bool); m[c]=False; R.append(est(E[:,m],Q[:,m]))
R=np.array(R); se=lambda i: float(np.sqrt((C-1)/C*((R[:,i]-R[:,i].mean())**2).sum()))
print(dict(samples=int(E.size), E=base[0], se_E=se(0), var=base[1], mu3_centered=base[2], se_mu3=se(2), lanczos1=base[3], se_lanczos1=se(3), gain=base[3]-base[0]))
