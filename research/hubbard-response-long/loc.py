import ctypes,os,numpy as np,pbf,hubbf as H
F32=bool(int(os.environ.get("RESP32","0"))); lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),"libloc32.so" if F32 else "libloc.so")); RT=np.float32 if F32 else np.float64; C,D,VP=ctypes.c_int,ctypes.c_double,ctypes.c_void_p; P=H.P
class Par(ctypes.Structure): _fields_=[(k,C) for k in ("L","N","K","KB","nf","nsh")]+[("U",D)]+[(k,VP) for k in ("nn","nb","nbB","shell","Phi","B","h0","h","w","u","v","t0","t","e0","e","eta","g","bPhi","gf","bPf")]+[("ns",C),("ncl",C)]+[(k,VP) for k in ("nbS","shS","ycl")]
NT=128
class Resp:
    """st: pbf.PState with mix; taus: imaginary times of the filters"""
    def __init__(s,st,taus=(0.4,),rmax=2):
        g=st.geo; assert g.mix and not np.any(st.cn); s.st=st; L=g.L; s.taus=taus; xy=np.stack([g.lat.x,g.lat.y],1); size=np.array([g.lx,g.ly]); d=np.abs(xy[:,None]-xy); a,b=np.minimum(d,size-d).transpose(2,0,1); N=sum(st.N); dl=pbf.disp(g.lx,g.ly,rmax); s.nbS=np.stack([g.S(g.lat.x+u,g.lat.y+v) for u,v in dl],1).astype(np.int32).copy(); fold=lambda u,v:(min(u,g.lx-u),min(v,g.ly-v)); sh=sorted({fold(*q) for q in dl},key=lambda q:(sum(q),-q[0])); s.shells=sh; s.nsh=len(sh); back=[dl.index((-u%g.lx,-v%g.ly)) for u,v in dl]; s.shS=np.array([[sh.index(fold(*q)) for q in dl],back],np.int32).copy(); yy=g.lat.y%g.lam; s.ycl=np.minimum(yy,g.lam-1-yy).astype(np.int32).copy(); s.ncl=g.lam//2; s.shell=s.shS
        k=xy*(2*np.pi/size); e=-2*np.cos(k).sum(1); e-=np.sort(e)[N//2-1]; ph=np.exp(1j*(xy@k.T)); f=lambda v,t: ((ph*np.exp(-t*np.maximum(0,v)))@ph.conj().T).real/L
        s.g=np.ascontiguousarray([f(e,t) for t in taus]); s.b=[f(-e,t) for t in taus]; s.bPhi=np.ascontiguousarray([np.kron(np.eye(2),b)@st.Phi[0] for b in s.b]); s.eta=np.ascontiguousarray(g.stag,np.float64); s.Phi=np.ascontiguousarray(st.Phi[0],np.float64)
        p=s.p=Par(); p.L,p.N,p.K,p.KB,p.nf,p.nsh,p.U=L,N,g.K,g.KB,len(taus),s.nsh,st.U; ptr=lambda a:a.ctypes.data; p.ns,p.ncl=s.nbS.shape[1],s.ncl; p.nbS,p.shS,p.ycl=ptr(s.nbS),ptr(s.shS),ptr(s.ycl); p.nn,p.nb,p.nbB,p.shell=ptr(g.nn),ptr(g.nb),ptr(g.nbB),ptr(s.shell); p.Phi,p.eta,p.g,p.bPhi=ptr(s.Phi),ptr(s.eta),ptr(s.g),ptr(s.bPhi)
        s.gf,s.bPf=np.ascontiguousarray(s.g,RT),np.ascontiguousarray(s.bPhi,RT); p.gf,p.bPf=ptr(s.gf),ptr(s.bPf)
        for q in ("B","h0","h","w","u","v","t0","t","e0","e"): setattr(p,q,ptr(getattr(st,q)))
        s.P=len(taus)*NT*s.nsh*s.ncl; assert lib.rk(ctypes.byref(p))==s.P
    def feat(s,conf,h=True):
        conf=np.ascontiguousarray(conf,np.int8); n=len(conf); f=np.empty((n,s.P),np.float32); fh=np.empty((n,s.P),np.float32) if h else None; e=np.zeros(n); l=np.zeros(n); lib.rfeat(ctypes.byref(s.p),C(n),P(conf),P(f),P(fh),P(e),P(l)); return f,fh,e,l
    def run(s,coef,c0,conf,rng,burn=0,ns=1,thin=1,pex=0.3,eloc=True):
        nc,L=conf.shape; oc=np.empty((ns,nc,L),np.int8); oe=np.zeros((ns,nc)) if eloc else None; ol=np.empty((ns,nc)); info=np.zeros(2); coef=np.ascontiguousarray(coef,np.float64); lib.rrun(ctypes.byref(s.p),P(coef),D(c0),C(nc),P(conf),P(rng),C(burn),C(ns),C(thin),D(pex),P(oc),P(oe),P(ol),P(info)); return oc,oe,ol,info
