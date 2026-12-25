"""derivative of the energy with respect to the strip's path values: along the line to another strip state, against finite differences"""
import sys,time; sys.argv=['x']; import qgopt; from qgopt import *; torch.set_num_threads(4); t0=time.time(); g=.68; H=6
src=open('qgloop.py').read(); ns=dict(globals()); a=src.index("def field("); b=src.index("def operator("); TOL=1e-3; R=Rows(H,g); exec(src[a:b]); p=torch.load('qA.pt')
A=pickle.load(open('C6_80.pkl','rb'))[0]; B=pickle.load(open('m6_80.pkl','rb'))[0]; ea=R.values(A.AL); eb=R.values(B.AL); print('path values',f'{time.time()-t0:.1f}s',flush=True)
c,e=field(ea,p); print('energy',e,f'{time.time()-t0:.1f}s',flush=True); d=sum(float((c[k][h]*(eb[k][h]-ea[k][h]).numpy()).sum()) for k in c for h in c[k]); print('derivative along the line',d,flush=True)
def E(t): ev={k:{h:ea[k][h]+t*(eb[k][h]-ea[k][h]) for h in ea[k]} for k in ea}; return float(energy(Edge(*R.dens(ev),3e-4,torch.float64),p[0],p[1],g,sym=True,fast=True).detach())
x=[E(t) for t in (-.1,0,.1,1)]; print('energies',x,'finite difference',(x[2]-x[0])/.2,'curvature',x[2]+x[0]-2*x[1],f'{time.time()-t0:.1f}s')
