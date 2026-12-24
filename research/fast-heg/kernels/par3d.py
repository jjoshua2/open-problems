"""Parameter block of sjb3d.cpp from an entry's own weights and its code's lattice functions."""
import numpy as np, ctypes as C, importlib.util
from par import build,fill,HERE,d,i
class Par(C.Structure):
    _fields_=[('A',d*9),('Ai',d*9),('s',d),('bcc',i),('Lc',d),('u',d*16*2),('eta',d*16*2),('nu',i),('neta',i),('nG',i),('G',d*3*128),('pG',d*128),('qG',d*128),('nK',i),('K',d*3*64),('wK',d*64),
     ('three',i),('cq',d*5*3),('wf',d*3),('r0',d),('gauss',i),('alpha',d),('site',d*3*256*2),('nk',i),('k',d*3*128)]
def uc(f,g,Lc): return np.r_[f[:1],(3*Lc**2*f[0]-g)/Lc**3,f[1:]]
def shells(B,m):
    I=np.array([(a,b,c) for a in range(-m,m+1) for b in range(-m,m+1) for c in range(-m,m+1)]);k=I@B;e=(k**2).sum(1);o=np.argsort(e,kind='stable');I,k,e=I[o],k[o],e[o]
    out=[];pos=np.array([tuple(v)>(0,0,0) for v in I])
    for j in np.where(pos)[0]:
        if not out or e[j]>out[-1][0]*(1+1e-7): out.append((e[j],[]))
        out[-1][1].append(k[j])
    return out   # half sets, by length
def sj3(info,inst,p,A):
    q=inst['params'];nu,nd,rs=int(q['N_up']),int(q['N_dn']),float(q['rs']);n=nu+nd;P=Par();B=2*np.pi*np.linalg.inv(A).T;fill(P.A,A.ravel());fill(P.Ai,np.linalg.inv(A).ravel());bcc=inst['lattice']=='bcc';sh=shells(B,5)
    if bcc:
        P.bcc=1;s=P.s=abs(A[0,0])*2;Lc=P.Lc=.99*s*np.sqrt(3)/4;pw=Lc**-(3.+np.arange(9));f=lambda a,g:np.r_[a[:1],3*a[0]-g*Lc,a[1:]]*pw[:9]   # (t-1)^3 sum c t^l -> (r-Lc)^3 sum c' r^l
        fill(P.u,np.stack([f(p['u_par'],.25),f(p['u_anti'],.5)]));P.nu=9;fill(P.eta,np.stack([p['eta_par'],p['eta_anti']])*pw[:8]);P.neta=8
        G=[(g,a,b) for (e,gs),a,b in zip(sh,p['p_par'],p['p_anti']) for g in gs];P.nG=len(G);fill(P.G,np.array([g for g,_,_ in G]));fill(P.pG,[.25*(a+b) for _,a,b in G]);fill(P.qG,[.25*(a-b) for _,a,b in G])
        K=[(4*g,w) for (e,gs),w in zip(sh,p['w_cf']) for g in gs];P.nK=len(K);fill(P.K,np.array([k for k,_ in K]));fill(P.wK,[w for _,w in K])
        P.gauss=1;P.alpha=float(np.exp(p['log_alpha']));S=[[],[]]
        for a in range(4):
            for b in range(4):
                for c in range(4): S[0 if nd==0 or (a+b+c)%2==0 else 1].append((a*A[0]+b*A[1]+c*A[2])/4)
        T=np.zeros((2,256,3));T[0,:len(S[0])]=S[0]
        if S[1]: T[1,:len(S[1])]=S[1]
        fill(P.site,T)
    else:
        sp=importlib.util.spec_from_file_location('st3',f"{HERE}/../{info['file']}");m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
        Lc=P.Lc=float(getattr(m,'LC',0)) or abs(A[0,0])/2
        U=np.stack([uc(p['u_par'],.25,Lc),uc(p['u_anti'],.5,Lc)]);P.nu=U.shape[1];fill(P.u,U);fill(P.eta,np.stack([p['eta_par'],p['eta_anti']]));P.neta=len(p['eta_par'])
        G=[(g,a) for (e,gs),a in zip(sh,p['p']) for g in gs];P.nG=len(G);fill(P.G,np.array([g for g,_ in G]));fill(P.pG,[a for _,a in G])
        k=np.array([g for e,gs in sh for g in gs]);nk=(nu-1)//2;assert nk in np.cumsum([len(gs) for _,gs in sh]);P.nk=nk;fill(P.k,k[:nk])
        if 'c3' in p and np.any(p['c3']):
            P.three=1;W=p['w_frac'] if 'w_frac' in p else np.array(m.W_FRAC);fill(P.wf,W);P.r0=Lc*(float(p['r0_frac']) if 'r0_frac' in p else m.R0_FRAC);cq=np.zeros((3,5));cq[:,1:]=-p['c3'].reshape(3,4)/n;fill(P.cq,cq)
    return P,build(n,nu,'sjb3d.cpp')
