"""Parameter block of crowd2d.cpp (upstream #95 and #141)."""
import numpy as np, ctypes as C, importlib.util
from par import build,fill,ushape,half,HERE,d,i
class Par(C.Structure):
    _fields_=[('L',d),('rs',d),('rc',d),('u',d*16*2),('eta',d*16*2),('nu',i),('neta',i),('nk',i),('k',d*2*128),('nm',i),('m',d*2*64),('cm',d*64),('nw',i),('wv',d*2*800),('cw',d*800),
     ('t30',d*30*4),('off',d*4),('scale',d*4),('kind',i*4),('ig',d),('fz',d*3*3),('a1',d),('a2',d),('a3',d),('rnode',d)]
def crowd(info,inst,p):
    sp=importlib.util.spec_from_file_location('stc',f"{HERE}/../{info['file']}");m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
    q=inst['params'];nu,nd,rs=int(q['N_up']),int(q['N_dn']),float(q['rs']);n=nu+nd;P=Par();P.L=L=float(np.sqrt(n*np.pi));P.rs=rs;b=p['base'];P.rc=rc=float(b[40])
    U=np.stack([ushape(b[0:8],1/3,rc),ushape(b[8:16],1.,rc)]);P.nu=U.shape[1];fill(P.u,U);fill(P.eta,np.stack([b[16:24],b[24:32]]));P.neta=8
    h=half(9);k=np.array(h[:(nu-1)//2],float);P.nk=len(k);fill(P.k,k*2*np.pi/L);sh=sorted({x*x+y*y for x,y in h})[:8];G=[g for g in h if g[0]**2+g[1]**2 in sh];P.nm=len(G);fill(P.m,np.array(G));fill(P.cm,[b[32+sh.index(g[0]**2+g[1]**2)] for g in G])
    P.nw=len(m._WAVES);assert P.nw<=800;fill(P.wv,m._WAVES);fill(P.cw,p['charge'][m._WAVE_BAND]/n)
    T=np.zeros((4,30));T[0,:20]=p['patch'][:20]
    for j,nm in enumerate(('residual','inner','outer')): T[j+1]=p[nm][:30]
    fill(P.t30,T);fill(P.off,[p['patch'][20],p['residual'][30],p['inner'][30],p['outer'][30]]);fill(P.scale,[p['patch'][21],2.,1.,1.]);P.kind[2]=P.kind[3]=1
    P.ig=float(p['inner_gaussian']);fill(P.fz,p['fields']);P.a1,P.a2,P.a3=map(float,p['crowd']);P.rnode=float(np.ravel(p['rnode'])[0]) if 'rnode' in p else 0.;assert set(p)<={'base','patch','residual','inner','inner_gaussian','outer','fields','charge','crowd','rnode'},set(p);return P,build(n,nu,'crowd2d.cpp')
