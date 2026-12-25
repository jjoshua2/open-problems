#!/usr/bin/env python3
"""Rigorous check of the dilute electron-gas floors.  No optimiser, no external data.
   python3 check/replay.py            checks every certificate in certs/ and writes floors.csv
   python3 check/replay.py FILE.json  checks one certificate
Theorem (REPORT.md): if K(0)<=1, |K|<=Kb and D>=P on r>0 then for every cell of N electrons at density rs and every
number x=eps^2 rs<=1:  E/N >= [cl+eps(1-1/N)G]/rs + (1-x) T_F/N.   Units rs=1 for all radial functions.
Every radial inequality is proved on cells [r,r+h] by  f >= min(end points) - h^2/8 max|f''| ; second derivatives are
bounded by their end point values plus h^2/8 times a term-by-term bound of the fourth derivative.  Rounding: every sum is
charged 1e-12 times the sum of the absolute values of its terms (true error < 1e-13 of it)."""
import json,sys,os,csv,glob,re
from fractions import Fraction as Fr
import numpy as np
from scipy.special import erfc
from mpmath import iv,mp
iv.prec=120; mp.prec=120
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
RND=1e-12
def load(path):
    c=json.load(open(path)); d={k:[Fr(repr(x)) for x in c[k]] for k in ('a','b','p','o')}
    for k in ('eps','tau','pw','eta','mu'): d[k]=Fr(repr(c[k]))
    j=max(range(len(d['p'])),key=lambda i:abs(d['p'][i])); d['p'][j]=1-sum(x for i,x in enumerate(d['p']) if i!=j)      # f(0)=1 exactly
    return d
def ivf(x): return iv.mpf(x.numerator)/x.denominator
def pairs(u,ex,sym=True):
    """coefficients and exponents of a product of two Gaussian sums: 1/gamma=1/a+1/b (exact rationals)"""
    c,e=[],[]
    for i in range(len(u)):
        for j in range(i,len(u)): c.append(u[i]*u[j]*(1 if i==j else 2)); e.append(ex[i]*ex[j]/(ex[i]+ex[j]))
    return c,e
def check(d,verbose=True,h=1e-4,r0=0.3,ra=1e-3,R=10.0):
    a,b,p,o,eps,tau,pw,eta,mu=(d[k] for k in ('a','b','p','o','eps','tau','pw','eta','mu')); ok=[]
    def need(name,cond):
        ok.append(bool(cond)); 
        if verbose and not cond: print("   FAILED:",name)
    need("signs",min(a+b)>0 and sorted(a)==a and sorted(b)==b and eps>0 and tau>0 and pw>2 and 0<eta<1 and mu>0 and sum(p)==1)
    pi=iv.pi; n=3/(4*pi); s4=iv.sqrt(4*pi)
    cp,al=pairs(p,a); ck,be=pairs(o,b); cl_,ga=[],[]
    for i in range(len(a)):
        for j in range(len(b)): cl_.append(p[i]*o[j]); ga.append(a[i]*b[j]/(a[i]+b[j]))
    # constants
    w0=sum((ivf(c)*2*iv.sqrt(ivf(x)/pi) for c,x in zip(cp,al)),iv.mpf(0)); Dh=2*pi*ivf(sum(x/y for x,y in zip(p,a)))
    L0=s4*ivf(sum(o)); cl=-w0/2-n*Dh/2; G=n*L0/2
    K0=sum((ivf(c)*(ivf(x)/pi)**iv.mpf(1.5) for c,x in zip(ck,be)),iv.mpf(0)); F0=sum((ivf(c)*(ivf(x)/pi)**iv.mpf(1.5) for c,x in zip(cp,al)),iv.mpf(0))
    need("K(0)<=1",K0.b<=1); need("Lhat(0)>=0",L0.a>=0)
    c1=float((ivf(eps)*n*L0).b)*(1+1e-14); e=float(eps); e1=e*(1+1e-15); e2=e*e*(1+1e-14)
    f=lambda L:np.array([float(x) for x in L]); cp,al,ck,be,cl_,ga=map(f,(cp,al,ck,be,cl_,ga)); a,b,p,o=map(f,(a,b,p,o)); tau,pw,eta,mu=map(float,(tau,pw,eta,mu)); S4=float(s4.mid)
    ck=ck*(be/np.pi)**1.5; cl_=cl_*S4*(ga/np.pi)**1.5
    def gauss(c,x,r,r2=None):
        """value, second derivative, sum of |terms| of both, and bound of the 4th derivative on [r,r2]"""
        v=dd=sv=sd=m4=0
        for ci,xi in zip(c,x):
            E=ci*np.exp(-xi*r*r); t=4*xi*xi*r*r; v=v+E; dd=dd+E*(t-2*xi); sv=sv+abs(E); sd=sd+abs(E)*(t+2*xi)
            X=xi*r2*r2; m4=m4+abs(E)*xi*xi*(16*X*X+48*X+12)
        return v,dd,sv,sd,m4
    def coul(c,x,r,r2):
        v=dd=sv=sd=m4=0
        for ci,xi in zip(c,x):
            s=np.sqrt(xi); W=erfc(s*r); T=2*s/np.sqrt(np.pi)*np.exp(-xi*r*r); X=xi*r2*r2
            t=ci*W/r; v=v+t; sv=sv+abs(t); t=abs(ci)*(2*W/r**3+2*T/r**2+2*xi*T); dd=dd+np.sign(ci)*t; sd=sd+t
            # Leibniz for (1/r)*erfc(s r): derivatives of erfc bounded with polynomial at r2 and exponential at r
            m4=m4+abs(ci)*(24*W/r**5+4*6*T/r**4+6*2*T*2*xi*r2/r**3+4*T*xi*(4*X+2)/r**2+T*xi**1.5*(8*X**1.5+12*np.sqrt(X))/r)
        return v,dd,sv,sd,m4
    def cells(r):
        """bounds for all cells [r_i,r_{i+1}]; returns the lower bounds of D-P and Kb-|K| on every cell"""
        r1,r2=r[:-1],r[1:]; hh=(r2-r1)*(1+1e-9); q=hh*hh/8; rr2=np.append(r2,r[-1]+hh[-1])
        ends=lambda X:np.maximum(abs(X[:-1]),abs(X[1:]))
        def pack(t):                                   # value, rounding error, sup|f|, sup|f'|, sup|f''|
            v,dd,sv,sd,m4=t; M2=ends(dd)+RND*ends(sd)+q*m4[:-1]*(1+1e-9); er=RND*sv
            return v,er,ends(v)+ends(er)+q*M2,(abs(v[1:]-v[:-1])+2*ends(er))/hh*(1+2e-9)+hh*M2,M2
        D,eD,_,_,D2=pack(coul(cp,al,r,rr2)); K,eK,_,_,Kk2=pack(gauss(ck,be,r,rr2)); L,eL,Ls,L1,L2=pack(gauss(cl_,ga,r,rr2))
        up=1+1e-12; u=(r/tau)**pw; A=(1-eta)*np.exp(-u); B=eta*np.exp(-mu*r*r); Kb=A+B; g=1/np.sqrt(1+Kb); phi=-np.expm1(-0.5*np.log1p(Kb))
        A1,B1,ua,ub=A[:-1]*up,B[:-1]*up,u[:-1]*(1-1e-12),u[1:]*up
        dA=A1*pw*ub/r2*up; ddA=A1*np.maximum((pw*ub/r2)**2,pw*(pw-1)*ub/r2**2)*up       # u/r, u/r^2 increase (pw>2)
        k1=dA+2*mu*r2*B1; k2=ddA+B1*np.maximum(4*mu*mu*r2*r2,2*mu); g1=k1/2; g2=0.75*k1**2+k2/2
        # curvature term (1/4)(Lap A)^+/(1+Kb) and (1/4)(Lap B)^+/(1+Kb)
        qq=lambda u:pw*pw*u*u-pw*(pw+1)*u
        hA=0.25*A*qq(u)/r**2/(1+Kb); Q=A1*np.maximum(pw*pw*ub*ub,pw*(pw+1)*ub); Q1=A1*(2*pw*pw*ub+pw*(pw+1)+pw*pw*ub*ub+pw*(pw+1)*ub); Q2=A1*(2*pw*pw+2*(2*pw*pw*ub+pw*(pw+1))+pw*pw*ub*ub+pw*(pw+1)*ub)
        ur=pw*ub/r2; urr=pw*(pw-1)*ub/r2**2; y0=Q/r1**2; y1=ur*Q1/r1**2+2*Q/r1**3; y2=(ur**2*Q2+urr*Q1)/r1**2+4*ur*Q1/r1**3+6*Q/r1**4
        hA2=0.25*(y2+2*y1*k1+y0*(2*k1**2+k2)); posA=ub>=(pw+1)/pw*(1-1e-9)
        hAp=np.where(posA,q*hA2,0.); hBu=0.25*B1*np.maximum(4*mu*mu*r2*r2-6*mu,0)*up
        node=D-eD-c1*phi*up-e2*(np.maximum(hA,0)*up+RND*0.25*A*(pw*pw*u*u+pw*(pw+1)*u)/r**2)-e1*(g*np.maximum(L+eL,0))*up
        low=np.minimum(node[:-1],node[1:])-q*(D2+c1*g2+e1*(L2+2*g1*L1+g2*Ls))*up-e2*(hAp+hBu)*up
        kn=np.minimum(Kb*(1-1e-12)-K-eK,Kb*(1-1e-12)+K-eK); klow=np.minimum(kn[:-1],kn[1:])-q*(Kk2+k2)*up
        return low,klow,low/np.minimum(D[:-1],D[1:])
    mr=mk=ml=(np.inf,0.); N=int(round((R-r0)/h)); chunk=20000
    for s in range(0,N,chunk):
        r=r0+h*np.arange(s,min(s+chunk,N)+1); lo,kl,rel=cells(r); i=rel.argmin(); ml=min(ml,(rel[i],r[i])); 
        i=lo.argmin(); mr=min(mr,(lo[i],r[i])); i=kl.argmin(); mk=min(mk,(kl[i],r[i])); need("D>=P on mesh from r=%.2f (min %.2e at r=%.4f)"%(r[0],lo.min(),r[lo.argmin()]),lo.min()>=0); need("|K|<=Kb on mesh from r=%.2f (min %.2e)"%(r[0],kl.min()),kl.min()>=0)
    # |K|<=Kb on [ra,r0]
    r=ra+(r0-ra)*np.arange(0,15001)/15000; r1,r2=r[:-1],r[1:]; hh=(r2-r1)*(1+1e-9); q=hh*hh/8; v,dd,sv,sd,m4=gauss(ck,be,r,np.append(r2,r0+h))
    u=(r/tau)**pw; A=(1-eta)*np.exp(-u); B=eta*np.exp(-mu*r*r); Kb=A+B; k2=A[:-1]*np.maximum((pw*u[1:]/r2)**2,pw*(pw-1)*u[1:]/r2**2)+B[:-1]*np.maximum(4*mu*mu*r2*r2,2*mu)
    kn=np.minimum(Kb-v,Kb+v)-RND*sv-1e-12; kl=np.minimum(kn[:-1],kn[1:])-q*(np.maximum(abs(dd[:-1]),abs(dd[1:]))+RND*sd[:-1]+q*m4[:-1]+k2)*(1+1e-9); need("|K|<=Kb on [ra,r0] (min %.2e)"%kl.min(),kl.min()>=0); mk=min(mk,(kl.min(),r[kl.argmin()]))
    # [0,ra]: K<=K0+K2 r^2/2+M4 r^4/24, Kb>=1-(1-eta)(r/tau)^pw-eta mu r^2
    K2=float((-2*ck*be).sum())+RND*float(abs(2*ck*be).sum()); M4=float((abs(ck)*be*be*12).sum())*(1+1e-9)
    kb0=(1-eta)*ra**(pw-2)/tau**pw+eta*mu       # either K curves down more than Kb, or 1-K(0) covers everything
    need("|K|<=Kb near 0",-K2/2-ra*ra*M4/24>=kb0*(1+1e-9) or float((1-K0).a)>=(max(K2,0)/2+ra*ra*M4/24+kb0)*ra*ra*(1+1e-9)); need("K>=-Kb near 0",float(K0.a)-abs(K2)*ra*ra-M4*ra**4>=0)
    # (0,r0]: D>=1/r-w(0), P<=c1(1-1/sqrt2)+eps sqrt(4 pi F(r=0) K(0)); the curvature term vanishes there
    need("D>=P on (0,r0]",1/r0-float(w0.b)>=(c1*(1-2**-.5)+e*float(iv.sqrt(4*pi*F0*K0).b))*(1+1e-9)); need("no curvature term below r0",(r0/tau)**pw<(pw+1)/pw*(1-1e-9) and 4*mu*r0*r0<6)
    # r>=R: everything else against the leading term p0^2 erfc(sqrt(a0/2) r)/r ; all ratios decrease (REPORT.md)
    i=int(al.argmin()); a0=al[i]; X=(R/tau)**pw; lead=cp[i]*erfc(np.sqrt(a0)*R)/R; o_=np.arange(len(al))!=i
    rest=(abs(cp[o_])*erfc(np.sqrt(al[o_])*R)/R).sum()+c1/2*((1-eta)*np.exp(-X)+eta*np.exp(-mu*R*R))+e2/4*((1-eta)*np.exp(-X)*pw**2*X**2/R**2+eta*4*mu*mu*R*R*np.exp(-mu*R*R))+e1*(abs(cl_)*np.exp(-ga*R*R)).sum()
    need("tail: exponents",cp[i]>0 and (al[o_]>a0).all() and (mu-a0)*R*R>2.01 and (ga.min()-a0)*R*R>1.01 and pw*X>=2*a0*R*R+2.01+2*pw and be.min()>mu)
    need("tail: D>=P beyond R (rest/lead %.3f)"%(rest/lead),rest*(1+1e-9)<=lead); need("tail: |K|<=Kb",(abs(ck)*np.exp(-be*R*R)).sum()*(1+1e-9)<=eta*np.exp(-mu*R*R))
    if verbose: print("   proved for all r: (D-P)/D >= %.2e (smallest at r=%.3f), Kb-|K| > 0; 1-K(0) >= %.1e; tail ratio at r=%g: %.3f"%(ml[0],ml[1],float((1-K0).a),R,rest/lead))
    return all(ok),cl,G,(mr,mk,ml)
def fermi_sum(shape,m):
    """sum of |k|^2 over the m lowest k-points at Gamma, in units (2 pi/a)^2 (exact integer), and a^3/Omega"""
    even={'sc':lambda h,k,l:True,'fcc':lambda h,k,l:(h-k)%2==0 and (k-l)%2==0,'bcc':lambda h,k,l:(h+k+l)%2==0}[shape]; c=14
    q=sorted(h*h+k*k+l*l for h in range(-c,c+1) for k in range(-c,c+1) for l in range(-c,c+1) if even(h,k,l))
    assert m==0 or q[m-1]<c*c; return sum(q[:m]),{'sc':1,'fcc':4,'bcc':2}[shape]
def floor_cell(inst,certs):
    s=inst.split('/')[1].split('_'); shape,N,up,dn,rs=s[0],int(s[1]),int(s[3]),int(s[4]),Fr(s[5]); assert up+dn==N; best=None; R=ivf(rs)
    tf=None
    for name,d,cl,G in certs:
        x=d['eps']**2*rs
        if x>1: continue
        v=(cl+ivf(d['eps'])*(1-ivf(Fr(1,N)))*G)/R
        if 1-x>Fr(1,1000) and shape in ('sc','fcc','bcc'):
            if tf is None:
                su,mult=fermi_sum(shape,up); sd,_=fermi_sum(shape,dn); a=iv.exp(iv.log(mult*N*4*iv.pi/3)/3)*R; tf=(2*iv.pi/a)**2/2*(su+sd)/N
            v+=ivf(1-x)*tf
        lo=mp.mpf(v.a)
        if best is None or lo>best[0]: best=(lo,name,float(x))
    f=mp.floor(best[0]*10**8)/10**8; return -Fr(int(-f*10**8+mp.mpf('0.25')),10**8),best[1],best[2]       # f is a multiple of 1e-8 already
def main(args):
    files=args or sorted(glob.glob(ROOT+'/certs/rs*.json'),key=lambda f:float(re.search(r'rs([\d.]+)\.json',f)[1])); certs=[]; good=True
    for f in files:
        d=load(f); ok,cl,G,_=check(d); J=cl+ivf(d['eps'])*G; good&=ok
        print("%s %s: eps %s, cl %.7f, G %.7f, floor*rs for N=inf %.7f"%("ok    " if ok else "FAILED",os.path.basename(f),float(d['eps']),float(cl.a),float(G.a),float(J.a)),flush=True)
        if ok: certs.append((os.path.basename(f)[:-5],d,cl,G))
    if args: return good
    rows=[]
    for r in csv.DictReader(open(ROOT+'/cells.csv')):
        fl,name,x=floor_cell(r['instance'],certs); e=float(r['best_energy']) if r['best_energy'] else None; o=float(r['registered']) if r['registered'] else None; f=float(fl); N=int(r['instance'].split('_')[1])
        if e is not None and f>e: print("ABOVE THE BEST ENERGY",r['instance'],f,e); good=False
        rows.append([r['instance'],r['best_energy'],r['registered'],"%.8f"%f,"%.8f"%(-float((-fl*N))),"" if e is None or o is None else "%.1f%%"%(100*(e-o)/abs(e)),"" if e is None else "%.1f%%"%(100*(e-f)/abs(e)),"new" if o is None else ("yes" if f>o else "no"),name,"%.4f"%x])
    rows.sort(key=lambda r:(float(r[0].split('_')[-1]),r[0]))
    with open(ROOT+'/floors.csv','w',newline='') as g:
        w=csv.writer(g); w.writerow(['instance','best_energy','registered','floor','floor_total','gap_registered','gap','better','certificate','x']); w.writerows(r for r in rows if r[7]!='no')
    k=[r for r in rows if r[7]!='no']; print("cells: %d checked, %d better than the registered floor, %d without a floor before; %d not better"%(len(rows),sum(r[7]=='yes' for r in rows),sum(r[7]=='new' for r in rows),len(rows)-len(k)))
    for r in rows:
        if r[7]=='no': print("   not better:",r[0],"registered",r[2],"this",r[3])
    print("ALL CERTIFICATES OK" if good else "SOMETHING FAILED"); return good
if __name__=="__main__": sys.exit(0 if main(sys.argv[1:]) else 1)
