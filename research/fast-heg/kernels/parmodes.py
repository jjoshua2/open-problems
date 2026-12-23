"""Parameter block of modes3d.cpp (upstream #52)."""
import numpy as np, ctypes as C
from itertools import product
from par import build,fill,d,i
class Par(C.Structure): _fields_=[('r',d),('L',d),('b',d*36),('v',d*57),('c',d*23),('nq',i),('npf',i),('nG',i),('q',d*3*128),('sh',i*128),('wq',d*64),('G',d*3*64),('W',d*4*64),('WS',d*4*64)]
def modes3(info,inst,p):
    n=14;P=Par();P.r=float(inst['params']['rs']);P.L=L=float((n*np.pi*4/3)**(1/3));k=2*np.pi/L;fill(P.b,p['base']);fill(P.v,p['field']);c=p['node'];fill(P.c,c)
    q=np.array([a for a in product(range(-3,4),repeat=3) if a>(0,)*3 and sum(t*t for t in a)<=13]);m=(q*q).sum(1);o=np.argsort(m,kind='stable');q,m=q[o],m[o];sh=np.unique(m);assert len(sh)==12 and len(q)<=128
    P.nq=len(q);fill(P.q,q);s=np.searchsorted(sh,m)
    for a,b in enumerate(s): P.sh[a]=int(b)
    P.npf=int((m<=sh[3]).sum());fill(P.wq,2*np.r_[1.,c[14:17]][s[:P.npf]])
    G=q[m<=4];G=np.vstack((G,-G));oc=np.vstack((np.zeros((1,3),int),q[m<=sh[0]]));dots=G@oc.T;g2=(G**2).sum(1)[:,None];hi=g2+2*dots+(oc**2).sum(1)[None]>sh[0]
    W=np.exp(-.06*k*k*g2)/(.4+k*k*(.5*g2+dots));perp=hi&(g2==1)&(dots==0);P.nG=len(G);assert P.nG<=64;fill(P.G,G);fill(P.W,W*(c[19]+c[20]*hi)+c[22]*perp);fill(P.WS,W*c[21]*hi)
    return P,build(n,7,'modes3d.cpp')
