import time; from qgopt import *; torch.set_num_threads(2); D=torch.load('D6_80.pt'); p=torch.load('qg6_80.pt')
for tol,d in ((1e-2,torch.float64),(1e-3,torch.float32)):
    Ed=Edge(*D,tol,d); r=[]
    for f in (False,True) if d==torch.float64 else (True,True):
        x=p.clone().requires_grad_(True); t=time.time(); e=energy(Ed,x[0],x[1],.68,sym=True,fast=f); e.backward(); r.append((float(e),x.grad)); print(tol,'fast' if f else 'slow','%.10f'%float(e),f'{time.time()-t:.2f}s',flush=True)
    print('difference %.1e, gradient %.1e of %.1e'%(abs(r[0][0]-r[1][0]),float((r[0][1]-r[1][1]).abs().max()),float(r[0][1].abs().max())))
