"""Fill the C++ parameter block of sjb2d.cpp from an entry's own weights."""
import numpy as np, ctypes as C, json, subprocess, os, sys
from itertools import product
HERE=os.path.dirname(os.path.abspath(__file__));d=C.c_double;i=C.c_int
class Par(C.Structure):
    _fields_=[('L',d),('Lc',d),('rs',d),('u',d*16*2),('eta',d*16*2),('nu',i),('neta',i),('nG',i),('G',d*2*128),('pG',d*128),('qG',d*128),('nk',i),('k',d*2*128),
     ('three',i),('nw3',i),('w',d*5),('wLc',d),('cq',d*3*7*5),('ext',i),('cx',d*5*3),('cb',d*5*3),('c4',d*5*3),('sat',d*7*3),('ang',i),('t30',d*30),('toff',d),('tRs',d),
     ('field',i),('cf',d*5*4),('cl',d),('c0',d),('agp',i),('nb',i),('kb',d*2*128),('sb',i*128),('bcs',d*16),('g1',d),('capw',d),('nn',i),('H',i),('nw',d*64*12),('nb_',d*64),('na',d*64),('bf',i),('bw',d*8*12),('bb',d*8),('bc',d*9*6),('ntri',i),('nvec',i),('v9',i),('v9h',d),('v9a2',d),('v9c2',d),('v9a1',d),('v9c1',d),('v9l1',d),('v9c',d),('v9s',d),('v9first',i),('v9n',i),('nkdn',i),('tcap',d)]
def fill(a,v): 
    v=np.asarray(v,float); b=np.ctypeslib.as_array(a); b[...]=0; b[tuple(slice(0,s) for s in v.shape)]=v
SRC=[''];KNOWN=set();MS=(1,2,3,4,6);WS=(1.2,2.,3.);sat=lambda m,w:3*np.exp(-.5*(2/w)**2)*(2/w)**m
def half(kmax):
    h=[p for p in product(range(-kmax,kmax+1),repeat=2) if p>(0,0)]; return sorted(h,key=lambda p:p[0]**2+p[1]**2)
def ushape(free,g,Lc): return np.r_[free[:1],(3*Lc**2*free[0]-g)/Lc**3,free[1:]]
def base(P,nup,ndn,rs,u_par,u_anti,e_par,e_anti,ps,Lc=None,pspin=None):
    n=nup+ndn;L=float(np.sqrt(n*np.pi)*rs);Lc=Lc or L/2;P.L=L;P.Lc=Lc;P.rs=rs;P.wLc=L/2;P.tRs=rs
    U=np.stack([ushape(u_par,1/3,Lc),ushape(u_anti,1.,Lc)]);P.nu=U.shape[1];fill(P.u,U);E=np.stack([e_par,e_anti]);P.neta=E.shape[1];fill(P.eta,E)
    h=half(8);sh=sorted({a*a+b*b for a,b in h});G=[(g,ps[s]) for s in range(len(ps)) for g in h if g[0]**2+g[1]**2==sh[s]]
    P.nG=len(G);fill(P.G,np.array([g for g,_ in G])*2*np.pi/L);fill(P.pG,[c for _,c in G])
    if pspin is not None: fill(P.qG,[pspin[sh.index(g[0]**2+g[1]**2)] for g,_ in G])
    k=np.array(h[:(nup-1)//2],float);e=(k**2).sum(1);assert (np.array(h[(nup-1)//2],float)**2).sum()>e.max();P.nk=len(k);fill(P.k,k*2*np.pi/L)
    if ndn: assert ndn==nup
def three(P,n,rs,c3,kind,scale=1.):
    P.three=1;fill(P.w,np.array(WS)*rs);q=np.zeros((3,7,3))
    if kind=='blind':
        ms=(0,)+MS if len(c3)==18 else MS
        for a,(w,m) in enumerate(product(range(3),ms)): q[w,m]+=np.array([1,2,1])*(-c3[a]/n)
    else:
        for a,(w,m) in enumerate(product(range(3),MS)): q[w,m]+=np.array([1,2,1])*(-c3[a]/n);q[w,m]+=np.array([c3[15+3*a],2*c3[17+3*a],c3[16+3*a]])*(-1/n)
    fill(P.cq,q*scale)
def ext(P,n,e,scale=1.):
    P.ext=1;e=np.asarray(e)*scale;S=np.array([[sat(m,w) for m in range(7)] for w in WS]);fill(P.sat,S)
    cx=np.array([[-e[5*c+m]/n/(S[a,MS[m]]*S[b,MS[m]]) for m in range(5)] for c,(a,b) in enumerate(((0,1),(0,2),(1,2)))])
    fill(P.cx,cx);fill(P.cb,-e[15:30].reshape(3,5)/n);fill(P.c4,-e[30:45].reshape(3,5)/n)
def build(N,NUP,src='sjb2d.cpp',tag=''):
    so=f'{HERE}/so/{src[:-4]}_{N}_{NUP}{tag}{os.environ.get("KTAG","")}.so';s=[f'{HERE}/{x}' for x in (src,'hv.hpp','drive.hpp')];os.makedirs(HERE+'/so',exist_ok=True)
    if not os.path.exists(so) or os.path.getmtime(so)<max(map(os.path.getmtime,s)):
        r=subprocess.run(['g++','-O3','-march=native','-fopenmp-simd','-fno-math-errno','-fno-trapping-math','-std=c++20','-shared','-fno-gnu-unique','-fPIC',*os.environ.get('KDEF','').split(),f'-DN={N}',f'-DNUP={NUP}',s[0],'-o',so+'.tmp','-lmvec','-lm'],capture_output=True,text=True)
        assert r.returncode==0,r.stderr[:3000];os.replace(so+'.tmp',so)
    l=C.CDLL(so);return l
D=np.ctypeslib.ndpointer(np.float64,flags='C')
class Kern:
    """log|psi|, sign and the kinetic pieces of one entry in C++."""
    def __init__(s,lib,P,ncoord):
        s.l=lib;s.nc=ncoord;assert lib.par_size()==C.sizeof(P),(lib.par_size(),C.sizeof(P));lib.setp(C.byref(P))
        lib.mrun.argtypes=[D,D,d,D,D,i,i,D,D,C.c_void_p];
        if hasattr(lib,'iters'): lib.iters.restype=d
        lib.logpsi.argtypes=[D,i,D,D];lib.lapl.argtypes=[D,i,D,D,D,C.c_void_p]
    def logpsi(s,x):
        x=np.ascontiguousarray(x,float);a=np.empty(len(x));b=np.empty(len(x));s.l.logpsi(x,len(x),a,b);return a,b
    def run(s,x,la,step,disp,logu,A):
        k,nc=logu.shape;x=np.array(x,float,order='C');la=np.array(la,float);acc=np.empty((k,nc),bool);c=lambda a:np.ascontiguousarray(a,float)
        NT=int(os.environ.get('NT','1'))
        if NT>1:
            from concurrent.futures import ThreadPoolExecutor as TP
            x=x.reshape(nc,-1);disp=np.asarray(disp).reshape(k,nc,-1);logu=np.asarray(logu);Ai=c(np.linalg.inv(A));A_=c(A);cut=np.array_split(np.arange(nc),min(nc,4*NT))
            def one(q):
                X=x[q].copy();l=la[q].copy();b=np.empty((k,len(q)),bool);s.l.mrun(X,l,step,c(disp[:,q]),c(logu[:,q]),k,len(q),A_,Ai,b.ctypes.data);x[q]=X;la[q]=l;acc[:,q]=b
            with TP(NT) as e: list(e.map(one,cut))
            return x,la,acc
        s.l.mrun(x,la,step,c(disp),c(logu),k,nc,c(A),c(np.linalg.inv(A)),acc.ctypes.data);return x,la,acc
    def lap(s,x):
        x=np.ascontiguousarray(x,float);o=[np.empty(len(x)) for _ in range(3)];s.l.lapl(x,len(x),*o,None);return o
def sjb(P,inst,p):
    q=inst['params'];nu,nd,rs=int(q['N_up']),int(q['N_dn']),float(q['rs']);n=nu+nd
    if 'base' in p:
        b=p['base'];Lc=b[40]
        if p['angular'].size if 'angular' in p else False:
            base(P,nu,nd,rs,b[0:8],b[8:16],b[16:24],b[24:32],b[32:40],Lc);P.three=1;fill(P.w,np.array(WS)*rs);cq=np.zeros((3,7,3))
            for w in range(3):
                for l in range(1,7): u,v,t=p['angular'][w,l];cq[w,l]=np.array([.5*u,v,.5*t])*WS[w]**(2*l)
            fill(P.cq,cq*p['coeff'][20])
            if 'ext' in p and p['ext'].size: ext(P,n,p['ext'],p['coeff'][20])
        else:
            base(P,nu,nd,rs,b[0:8],b[8:16],b[16:24],b[24:32],b[32:36]);three(P,n,rs,p['c3'],'spin' if nd else 'blind',p['coeff'][20]);ext(P,n,p['ext'],p['coeff'][20])
        P.field=1;c=p['coeff'];fill(P.cf,c[:20].reshape(4,5));P.c0=c[21]
        if 'quad_t' in p and p['quad_t'].size: P.ang=1;fill(P.t30,p['quad_t']);P.toff=float(np.asarray(p['quad_off']).sum())
    elif 'w' in p:
        pad=lambda a:np.r_[a,np.zeros(8-len(a))]
        base(P,nu,nd,rs,p['u_par'],p['u_anti'],p['eta_par'],p['eta_anti'],pad(p['p']),Lc=float(p['cutoff']) if 'cutoff' in p else None,pspin=pad(p['ps']));P.capw=float(p['w'][0])
        if 'nn_w' in p: P.nn=1;P.H=p['nn_w'].shape[1];fill(P.nw,p['nn_w']);fill(P.nb_,p['nn_b']);fill(P.na,p['nn_a'])
        if 'bf_c' in p: g=np.random.default_rng(637881);P.bf=1;fill(P.bw,g.normal(0,.7/np.sqrt(12),(12,8)));fill(P.bb,g.normal(0,.5,8));fill(P.bc,p['bf_c'])
        assert not {'v8','v10'}&set(p)
        if 'v9' in p: P.v9=1;P.v9h,P.v9a2,P.v9c2,P.v9a1,P.v9c1=map(float,p['v9'][:5]);P.v9l1=float(p['v9_lam1']);P.v9c=float(p['v9_c']);P.v9s=float(p['v9_sign']);P.v9first=int(p['v9_afirst']>.5);P.v9n=len(p['v9_nsteps'])
        lib=build(n,nu)
        if 'c3' in p: t=p['j3_tri'].astype(np.int32).copy(order='C');v=p['j3_vec'].astype(float).copy(order='C');P.ntri=len(t);P.nvec=len(v);lib.set_triads(t.ctypes.data_as(C.c_void_p),v.ctypes.data_as(C.c_void_p),p['c3'].ctypes.data_as(C.c_void_p),len(t),len(v),len(p['c3']))
        return lib
    else:
        base(P,nu,nd,rs,p['u_par'],p['u_anti'],p['eta_par'],p['eta_anti'],p['p'],pspin=p.get('ps'))
        if 'theta' in p and 'tcap' in p: p={k:v for k,v in p.items() if k not in('theta','cap')}   # copies of the numbers above that the state never reads (#181)
        assert set(p)<={'u_par','u_anti','eta_par','eta_anti','p','ps','c3','c3ext','tcap','cext','agp_bcs','agp_g1','ang','ang_center'}|KNOWN,set(p)
        wide=len(p['c3'])==25                                    # five widths, one coefficient each (#40)
        three(P,n,rs,p['c3'][:15] if wide else p['c3'],'spin' if len(p['c3'])==60 else 'blind')
        if wide:
            import re;ws=eval(re.search(r'WS = (\([\d., ]+\))',open(f"{HERE}/../{SRC[0]}").read()).group(1));assert len(ws)==5
            P.nw3=5;W=np.array(ws)*rs
            for j in range(5): P.w[j]=W[j]
            for a,(w,m) in enumerate(product((3,4),MS)):
                for z,f in enumerate((1,2,1)): P.cq[w][m][z]=-f*p['c3'][15+a]/n
        if 'c3ext' in p:      # two more widths, coefficients of all, same-spin and opposite-spin sums
            import re;ws=eval(re.search(r'WS=(\([\d.,]+\))',open(f"{HERE}/../{SRC[0]}").read()).group(1));assert ws[:3]==WS and len(ws)==5
            P.nw3=5;W=np.array(ws)*rs
            for j in range(5): P.w[j]=W[j]
            for a,(w,m) in enumerate(product((3,4),MS)):
                e=p['c3ext'][3*a:3*a+3];v=np.array([1,2,1])*e[0]+np.array([1,0,0])*e[1]+np.array([0,0,1])*e[2]
                for z in range(3): P.cq[w][m][z]=-v[z]/n
        if 'tcap' in p: P.tcap=float(p['tcap']);assert not {'cext','field'}&set(p)
        if 'cext' in p: ext(P,n,p['cext'])
        if 'agp_bcs' in p:
            h=half(10);e=[a*a+b*b for a,b in h];occ=(nu-1)//2;up=sorted({z for z in e if z>e[occ-1]})[:len(p['agp_bcs'])];kb=[(g,-1) for g in h[:occ]]+[(g,up.index(z)) for g,z in zip(h,e) if z in up]
            P.agp=1;P.nb=len(kb);assert P.nb<=128;fill(P.kb,np.array([g for g,_ in kb])*2*np.pi/P.L);P.sb[:len(kb)]=[c for _,c in kb];fill(P.bcs,p['agp_bcs']);P.g1=float(p['agp_g1'][0])
        if 'ang' in p: P.ang=1;fill(P.t30,p['ang']);P.toff=-float(p['ang']@p['ang_center'])
    return build(n,nu)
def rawpar(P_):
    info=json.load(open(f'{HERE}/../code/{P_}/info.json'));return {k:np.asarray(v,float) for k,v in np.load(f"{HERE}/../{info['params']}").items()}
def kernel(P_): # P_ = PR number
    info=json.load(open(f'{HERE}/../code/{P_}/info.json'));SRC[0]=info['file'];inst=json.load(open(f"/home/claude/qmbl/data/{info['instance']}.json"));p={k:np.asarray(v,float) for k,v in np.load(f"{HERE}/../{info['params']}").items()}
    q=inst['params'];n=int(q['N_up'])+int(q['N_dn']);dim=int(inst['model'][3])
    if 'ws0' in p and 'pw' in p:
        from pair2 import Pair2;k=Pair2(inst,p);k.P=None;return info,inst,p,k
    if 'cutoff' in p and inst['model']=='HEG2D' and 'log_change' in open(f"{HERE}/../{info['file']}").read():
        from parflow import flow;P,lib=flow(info,inst,p)
    elif 'node' in p and 'node_ext' not in p:
        from parmodes import modes3;P,lib=modes3(info,inst,p)
    elif 'pf_w' in p:
        from parpair import pair26;P,lib=pair26(info,inst,p)
    elif 'triad_flow' in p:
        from par26 import flow26;P,lib=flow26(info,inst,p)
    elif 'crowd' in p:
        from parcrowd import crowd;P,lib=crowd(info,inst,p)
    elif inst['model']=='HEG3D' and inst['lattice']=='fcc' and set(p)=={'u_par','u_anti','eta_par','eta_anti','p','theta36'} and not os.environ.get('NOCAP3'):
        from cap3 import Cap3;from cell import cell;k=Cap3(info,inst,p,cell(inst));k.P=None;return info,inst,p,k
    elif inst['model']=='HEG3D':
        from par3d import sj3;from cell import cell;P,lib=sj3(info,inst,p,cell(inst))
    else: P=Par();lib=sjb(P,inst,p)
    k=Kern(lib,P,n*dim);k.P=P;return info,inst,p,k
