import sys, ctypes as C, json
import numpy as np
from scipy.optimize import minimize
from source import graph, inputs, check

search=C.CDLL('./search.so').energy
search.argtypes=[C.c_int,C.c_double,np.ctypeslib.ndpointer(dtype=np.float64,shape=(8,),flags="C_CONTIGUOUS")]
search.restype=C.c_double

def propose(s,h,L,U0):
    n=s*s
    edges,nbr=graph(s)
    h=float(h)
    # Fit only symmetry-related parameters. No reference energies or stochastic seeds.
    def score(x):return search(s,h,x)
    base=np.zeros(8)
    check(abs(n*score(base)+n*h)<1e-10)
    base[:6]=np.arctan2(4,3)
    check(abs(n*score(base)+.6*n*h+.64*len(edges))<1e-9)
    m=np.ones((s,s))
    for _ in range(180):
        z=np.pad(m,1)
        f=z[1:-1,2:]+z[1:-1,:-2]+z[2:,1:-1]+z[:-2,1:-1]
        m=f/np.hypot(h,f)
    best=None
    for init in [np.zeros(6),np.arcsin([m[0,0],m[0,s//2],m[s//2,s//2]]*2)*.8]:
        opt=minimize(score,np.r_[init,.11,.06],method='L-BFGS-B',options={'maxiter':110,'ftol':1e-12,'gtol':1e-8})
        if best is None or opt.fun<best.fun: best=opt
    angles=np.rint(10000*np.tan(best.x/2)).astype(int).tolist()
    print(s,h,angles,best.nfev,best.fun,float(L/n),float(U0/n),flush=True)
    return dict(t=[angles[3*((i//s+i%s)%2)+len(nbr[i])-2] for i in range(n)],
                p=[angles[6]]*len(edges),q=[angles[7]]*len(edges),m=np.rint(m.ravel()*10**8).astype(int).tolist())

if __name__=='__main__':
    witnesses={name:propose(*row) for name,row in inputs(sys.argv[1]).items()}
    print(json.dumps(witnesses,separators=(',',':')),file=open('witness.json','w'))
