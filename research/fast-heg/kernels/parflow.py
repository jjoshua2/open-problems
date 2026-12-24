"""Parameter block of flow2d.cpp for the entries with the outer Gaussian flow; constants are read from the entry's own closures."""
import numpy as np, ctypes as C, json, os, re, importlib.util, sys
from par import build,fill,Kern,ushape,half,HERE,d,i
class Par(C.Structure):
    _fields_=[('L',d),('Lc',d),('rs',d),('rate',d),('layers',i),('h',d),('u',d*16*2),('eta',d*16*2),('nu',i),('neta',i),('capw',d),('nk',i),('k',d*2*128),
     ('nm',i),('m',d*2*2400),('cm',d*2400),('nms',i),('ms',d*2*64),('cms',d*64),('nW',i),('sW',d*12),('cW',d*12),('three',i),('S3',d*12*12),('gr',d*2),('ar',d),('pP',d),('alpha',d),('eta0',d),('kD',d),('tcap',d)]
def closure(f): return dict(zip(f.__code__.co_freevars,(c.cell_contents for c in f.__closure__ or ())))
def find(f,name,seen=None):
    """the function or value called name in the closures reachable from f"""
    seen=seen or set()
    if id(f) in seen or not getattr(f,'__closure__',None): return None
    seen.add(id(f));c=closure(f)
    if name in c: return c[name]
    for v in c.values():
        w=getattr(v,'__wrapped__',v)
        if callable(w):
            r=find(w,name,seen)
            if r is not None: return r
def flow(info,inst,p):
    f=f"{HERE}/../{info['file']}";src=open(f).read();sp=importlib.util.spec_from_file_location('st',f);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);ap=m.build(inst)
    q=inst['params'];nu,nd,rs=int(q['N_up']),int(q['N_dn']),float(q['rs']);n=nu+nd;P=Par();L=P.L=float(np.sqrt(n*np.pi)*rs);P.rs=rs;P.rate=n/26;P.h=1/8;P.layers=2 if 'def layer(' in src and 'layer(lambda' in src else 1
    Lc=P.Lc=float(p['cutoff']);pad=lambda a:np.r_[a,np.zeros(8-len(a))]
    U=np.stack([ushape(p['u_par'],1/3,Lc),ushape(p['u_anti'],1.,Lc)]);P.nu=U.shape[1];fill(P.u,U);fill(P.eta,np.stack([p['eta_par'],p['eta_anti']]));P.neta=len(p['eta_par']);P.capw=float(p['w'][0]) if 'w' in p else 0.
    k=np.array(half(9)[:(nu-1)//2],float);P.nk=len(k);fill(P.k,k*2*np.pi/L)
    lc=find(ap,'log_change');am=find(ap,'amplitude');c=closure(lc);a=closure(am);t=float(a['t']);pc=1+rs/20
    P.alpha=float(a['alpha']);P.eta0=3.5;P.gr[0]=1/3;P.gr[1]=1.;P.ar=4/rs;M={};add=lambda V,W:[M.__setitem__(tuple(int(x) for x in v),M.get(tuple(int(x) for x in v),0)+float(w)) for v,w in zip(np.asarray(V),W)]
    if 'wmix' in p:      # refitted states: the strengths of the amplitude layer are parameters, with a bounded three-electron term
        ly=p['layer'];WP=np.asarray(c['WP'],float);w=-p['wmix']*WP*t;P.pP=-ly[0]*t/L;P.kD=L**2/(2*t)*ly[1];P.nW=len(WP)+1;fill(P.sW,np.r_[w,-w.sum()]);fill(P.cW,np.r_[1/(4*np.sqrt(WP*t)),1/(4*np.sqrt(t))]);assert P.nW<=12
        add(c['v'],ly[2]*(np.asarray(c['wgt'])-((1-float(p['prof']))*np.asarray(c['cut']) if 'prof' in p else 0.)));add(a['modes'],P.pP*np.asarray(a['weights']))
        P.tcap=float(p['tcap']) if 'tcap' in p and float(p['tcap'])<1e6 else 0.;assert set(p)<={'u_par','u_anti','eta_par','eta_anti','p','ps','cutoff','layer','wmix','tri','tcap','prof','cell','w'},set(p)
        P.three=1;S=np.zeros((12,12));S[np.triu_indices(12)]=p['tri'];o=[2*b+s for s in range(2) for b in range(6)];fill(P.S3,((S+S.T)/2)[np.ix_(o,o)])
    else:
        # amplitude: pc*P - L^2/(2t)/pc |D|^2, checked against the source text
        s=re.search(r'return ([\d.]+|pc) \* P - L\*\*2 / \(2 \* t\) \* \(g @ g\) / ([\d.]+|pc)',src[src.index('def amplitude'):]);assert s and s.group(1)==s.group(2) and (s.group(1)=='pc' or abs(float(s.group(1))-pc)<1e-12),s
        P.pP=-pc*t/L;P.alpha=float(a['alpha']);P.eta0=3.5;P.kD=L**2/(2*t)/pc
        body=src[src.rindex('def log_change'):];sg=-1. if re.search(r'W = -s_ \*',body[:600]) else 1.;sc=.5 if 'return 0.5 * (W' in body[:900] else 1.;assert sg<0 or 'W = s_ *' in body
        s_=float(c['s_']);P.nW=2;fill(P.sW,np.array([1.,-1.])*sg*sc*s_);fill(P.cW,[1/(4*np.sqrt(s_)),1/(4*np.sqrt(t))]);P.gr[0]=1/3;P.gr[1]=1.;P.ar=4/rs
        pass
        for v,w in zip(np.asarray(c['v']),np.asarray(c['wgt'])): M[tuple(int(x) for x in v)]=M.get(tuple(int(x) for x in v),0)+sc*float(w)
        for v,w in zip(np.asarray(a['modes']),np.asarray(a['weights'])): M[tuple(int(x) for x in v)]=M.get(tuple(int(x) for x in v),0)+P.pP*float(w)
    M={k:v for k,v in M.items() if abs(v)>1e-16};assert len(M)<=2400,len(M);P.nm=len(M);fill(P.m,np.array(list(M)));fill(P.cm,np.array(list(M.values())))
    h=half(8);sh=sorted({x*x+y*y for x,y in h})[:8];G=[g for g in h if g[0]**2+g[1]**2 in sh];I=[sh.index(g[0]**2+g[1]**2) for g in G];ps=pad(p['ps']) if 'ps' in p else np.zeros(8)
    P.nms=2*len(G);assert P.nms<=64;fill(P.ms,np.array(G+G));fill(P.cms,np.r_[pad(p['p'])[I],ps[I] if nd else np.zeros(len(G))])
    return P,build(n,nu,'flow2d.cpp')
