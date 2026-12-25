# python3 startrpa.py CELL OUT : smooth repulsive pair term of range ~ sqrt(rs), no other terms
import sys, numpy as np, dense
def ustart(ga,F,Lc):
    t=np.linspace(0,1,2001); c3=(t-1)**3; A=np.stack([c3*(1+3*t)]+[c3*t**l for l in range(2,9)],1); rhs=-ga*F*np.exp(-t*Lc/F)+ga*Lc*(t-1)**3*t; w=np.sqrt(t); return np.linalg.lstsq(A*w[:,None],rhs*w,rcond=1e-6)[0]
cell,out=sys.argv[1:3]; g=dense.gas(cell); s=dense.start(g); q=g.rs**.5; s['c'][1:9]=ustart(1/3,2.4*q,g.Lc); s['c'][9:17]=ustart(1.,1.5*q,g.Lc); np.savez(out,**s)
