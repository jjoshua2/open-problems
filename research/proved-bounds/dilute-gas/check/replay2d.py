#!/usr/bin/env python3
"""Rigorous check of the two-dimensional floors (certs2d/), same method as replay.py.  Writes floors2d.csv.
Theorem (REPORT.md, part 2D): E/N >= [cl + (eps/2)(n T0 - T_per(0))]/rs + (1-x) T_F/N for every cell with x = eps^2 rs <= 1, if
 K(0)<=1, |K|<=Kb;  Lh(q)^2 <= q^2 w2(q) Kh(q) for all q;  D >= 2 eps n T0 [1-g] + eps g (L+T)^+ + (eps^2/4)(Lap Kb)^+/(1+Kb) for all r>0."""
import sys,os,json,glob,re,csv
from fractions import Fraction as Fr
import numpy as np
from scipy.special import erfc
from mpmath import iv,mp
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from replay import ivf,pairs,RND,ROOT
def load(path):
    c=json.load(open(path)); d={k:[Fr(repr(x)) for x in c[k]] for k in 'abcdpolt'}
    for k in ('eps','tau','pw','eta','mu'): d[k]=Fr(repr(c[k]))
    j=max(range(len(d['p'])),key=lambda i:abs(d['p'][i])); d['p'][j]=1-sum(x for i,x in enumerate(d['p']) if i!=j); return d
def pg(c0,c1,x,r,r2):
    """sum (c0+c1 r^2) exp(-x r^2): value, second derivative, their sums of |terms|, bound of the 4th derivative on [r,r2]"""
    v=dd=sv=sd=m4=0
    for a,b,y in zip(c0,c1,x):
        E=np.exp(-y*r*r); s=r*r; t=4*y*y*s; v=v+(a+b*s)*E; sv=sv+(abs(a)+abs(b)*s)*E
        dd=dd+(a*(t-2*y)+b*(2-10*y*s+t*s))*E; sd=sd+(abs(a)*(t+2*y)+abs(b)*(2+10*y*s+t*s))*E; X=y*r2*r2
        m4=m4+(abs(a)*y*y*(16*X*X+48*X+12)+abs(b)*y*(24+156*X+112*X*X+16*X**3))*E
    return v,dd,sv,sd,m4
def ec(c,s,r,r2,div):
    """sum c erfc(s r) (div=False) or sum c erfc(s r)/r (div=True)"""
    v=dd=sv=sd=m4=0
    for ci,si in zip(c,s):
        x=si*si; W=erfc(si*r); T=2*si/np.sqrt(np.pi)*np.exp(-x*r*r); X=x*r2*r2; e3=T*x*(4*X+2); e4=T*x**1.5*(8*X**1.5+12*np.sqrt(X))
        if div: t=ci*W/r; u=abs(ci)*(2*W/r**3+2*T/r**2+2*x*T); q=24*W/r**5+24*T/r**4+12*T*2*x*r2/r**3+4*e3/r**2+e4/r
        else: t=ci*W; u=abs(ci)*T*2*x*r; q=e4
        v=v+t; sv=sv+abs(t); dd=dd+np.sign(ci)*u; sd=sd+u; m4=m4+abs(ci)*q
    return v,dd,sv,sd,m4
ends=lambda X:np.maximum(abs(X[:-1]),abs(X[1:]))
def pack(t,hh):
    v,dd,sv,sd,m4=t; q=hh*hh/8; M2=ends(dd)+RND*ends(sd)+q*m4[:-1]*(1+1e-9); er=RND*sv
    return v,er,ends(v)+ends(er)+q*M2,(abs(v[1:]-v[:-1])+2*ends(er))/hh*(1+2e-9)+hh*M2,M2
def check(d,verbose=True,h=1e-4,r0=0.05,ra=1e-3,R=10.0,hq=2.5e-4,Q=45.0):
    a,b,c,dd_,p,o,l,t=(d[k] for k in 'abcdpolt'); eps,tau,pw,eta,mu=(d[k] for k in ('eps','tau','pw','eta','mu')); ok=[]
    def need(name,cond):
        ok.append(bool(cond))
        if verbose and not cond: print("   FAILED:",name)
    need("signs",min(a+b+c+dd_)>0 and sorted(a)==a and sorted(b)==b and sorted(c)==c and eps>0 and tau>0 and pw>2 and 0<eta<1 and mu>0 and sum(p)==1 and min(t)>=0 and l[0]>0 and min(dd_)>=c[0])
    pi=iv.pi; n=1/pi; cp,al=pairs(p,a); ck,be=pairs(o,b)
    w0=sum((ivf(x)*2*iv.sqrt(ivf(y)/pi) for x,y in zip(cp,al)),iv.mpf(0)); Dh=2*iv.sqrt(pi)*sum((ivf(x)/iv.sqrt(ivf(y)) for x,y in zip(cp,al)),iv.mpf(0)); cl=-w0/2-n*Dh/2
    K0=sum((ivf(x*y) for x,y in zip(ck,be)),iv.mpf(0))/pi; T0=ivf(sum(t)); need("K(0)<=1",K0.b<=1)
    c1=float((2*ivf(eps)*n*T0).b)*(1+1e-14); e=float(eps); e1=e*(1+1e-15); e2=e*e*(1+1e-14)
    f=lambda L:np.array([float(x) for x in L]); cp,al,ck,be,a,b,c,dd_,p,o,l,t=map(f,(cp,al,ck,be,a,b,c,dd_,p,o,l,t)); tau,pw,eta,mu=map(float,(tau,pw,eta,mu))
    ck=ck*be/np.pi; M0=np.concatenate([l*4*c*c/np.pi,t*dd_/np.pi]); M1=np.concatenate([-l*4*c**3/np.pi,0*t]); Mx=np.concatenate([c,dd_]); up=1+1e-12; z=0*ck
    def kb(r): u=(r/tau)**pw; return u,(1-eta)*np.exp(-u),eta*np.exp(-mu*r*r)
    def cells(r):
        r1,r2=r[:-1],r[1:]; hh=(r2-r1)*(1+1e-9); q=hh*hh/8; rr2=np.append(r2,r[-1]+hh[-1])
        D,eD,_,_,D2=pack(ec(cp,np.sqrt(al),r,rr2,True),hh); K,eK,_,_,Kk2=pack(pg(ck,z,be,r,rr2),hh); L,eL,Ls,L1,L2=pack(pg(M0,M1,Mx,r,rr2),hh)
        u,A,B=kb(r); Kb=A+B; g=1/np.sqrt(1+Kb); phi=-np.expm1(-0.5*np.log1p(Kb)); A1,B1,ub=A[:-1]*up,B[:-1]*up,u[1:]*up
        dA=A1*pw*ub/r2*up; ddA=A1*np.maximum((pw*ub/r2)**2,pw*(pw-1)*ub/r2**2)*up; k1=dA+2*mu*r2*B1; k2=ddA+B1*np.maximum(4*mu*mu*r2*r2,2*mu); g1=k1/2; g2=0.75*k1**2+k2/2; P2=pw*pw
        hA=0.25*A*P2*(u*u-u)/r**2/(1+Kb); eh=RND*0.25*A*P2*(u*u+u)/r**2; q0=P2*np.maximum(ub*ub,ub); q1=P2*(2*ub+1); Q=A1*q0; Q1=A1*(q1+P2*(ub*ub+ub)); Q2=A1*(2*P2+2*q1+P2*(ub*ub+ub))
        ur=pw*ub/r2; urr=pw*(pw-1)*ub/r2**2; y0=Q/r1**2; y1=ur*Q1/r1**2+2*Q/r1**3; y2=(ur**2*Q2+urr*Q1)/r1**2+4*ur*Q1/r1**3+6*Q/r1**4; hA2=0.25*(y2+2*y1*k1+y0*(2*k1**2+k2))
        hAp=np.where(ub>=1-1e-9,q*hA2,0.); hBu=0.25*B1*np.maximum(4*mu*mu*r2*r2-4*mu,0)*up
        node=D-eD-c1*phi*up-e2*(np.maximum(hA,0)*up+eh)-e1*(g*np.maximum(L+eL,0))*up
        low=np.minimum(node[:-1],node[1:])-q*(D2+c1*g2+e1*(L2+2*g1*L1+g2*Ls))*up-e2*(hAp+hBu)*up
        kn=np.minimum(Kb*(1-1e-12)-K-eK,Kb*(1-1e-12)+K-eK); return low,np.minimum(kn[:-1],kn[1:])-q*(Kk2+k2)*up,low/np.minimum(D[:-1],D[1:])
    i=int(al.argmin()); o_=np.arange(len(al))!=i       # R: smallest radius of the list where the slowest term of D dominates
    for R in (10.,12.,14.,16.):
        if (abs(cp[o_])*erfc(np.sqrt(al[o_])*R)).sum()<0.5*cp[i]*erfc(np.sqrt(al[i])*R): break
    ml=(9.,0.); N=int(round((R-r0)/h))
    for s in range(0,N,20000):
        r=r0+h*np.arange(s,min(s+20000,N)+1); lo,kl,rel=cells(r); i=rel.argmin(); ml=min(ml,(rel[i],r[i])); need("D>=P from r=%.2f (min %.2e at %.4f)"%(r[0],lo.min(),r[lo.argmin()]),lo.min()>=0); need("|K|<=Kb from r=%.2f (min %.2e at %.4f)"%(r[0],kl.min(),r[kl.argmin()]),kl.min()>=0)
    # |K|<=Kb on [ra,r0] and near 0
    r=ra+(r0-ra)*np.arange(0,5001)/5000; r1,r2=r[:-1],r[1:]; hh=(r2-r1)*(1+1e-9); q=hh*hh/8; v,dv,sv,sd,m4=pg(ck,z,be,r,np.append(r2,r0+h)); u,A,B=kb(r); Kb=A+B
    k2=A[:-1]*np.maximum((pw*u[1:]/r2)**2,pw*(pw-1)*u[1:]/r2**2)+B[:-1]*np.maximum(4*mu*mu*r2*r2,2*mu); kn=np.minimum(Kb-v,Kb+v)-RND*sv-1e-12; kl=np.minimum(kn[:-1],kn[1:])-q*(ends(dv)+RND*sd[:-1]+q*m4[:-1]+k2)*(1+1e-9); need("|K|<=Kb on [ra,r0] (min %.2e)"%kl.min(),kl.min()>=0)
    K2=float((-2*ck*be).sum())+RND*float(abs(2*ck*be).sum()); M4=float((abs(ck)*be*be*12).sum())*(1+1e-9); kb0=(1-eta)*ra**(pw-2)/tau**pw+eta*mu
    need("|K|<=Kb near 0",-K2/2-ra*ra*M4/24>=kb0*(1+1e-9) or float((1-K0).a)>=(max(K2,0)/2+ra*ra*M4/24+kb0)*ra*ra*(1+1e-9)); need("K>=-Kb near 0",float(K0.a)-abs(K2)*ra*ra-M4*ra**4>=0)
    # (0,r0]: D>=1/r-w(0), P<=c1(1-1/sqrt2)+eps sum|terms|, no curvature term
    need("D>=P on (0,r0]",1/r0-float(w0.b)>=(c1*(1-2**-.5)+e*float((abs(M0)+abs(M1)*r0*r0).sum()))*(1+1e-9)); need("no curvature below r0",(r0/tau)**pw<1-1e-9 and mu*r0*r0<1)
    # r>=R: L+T<=0 (its leading term is -l0 (c0/pi) 4 c0^2 r^2 exp(-c0 r^2)); the rest against p0^2 erfc(sqrt(a0) r)/r
    x0=c[0]; g_=lambda y:np.exp(-(y-x0)*R*R); pos=(l[0]*4*x0**2+(abs(l[1:])*(4*c[1:]**2+4*c[1:]**3*R*R)*g_(c[1:])).sum()+(t*dd_*g_(dd_)).sum())/np.pi; need("tail: L+T<=0 beyond R (%.3f)"%(pos/(l[0]*4*x0**3*R*R/np.pi)),pos*(1+1e-9)<=l[0]*4*x0**3*R*R/np.pi)
    i=int(al.argmin()); a0=al[i]; X=(R/tau)**pw; lead=cp[i]*erfc(np.sqrt(a0)*R)/R; o_=np.arange(len(al))!=i; BR=eta*np.exp(-mu*R*R); AR=(1-eta)*np.exp(-X)
    rest=(abs(cp[o_])*erfc(np.sqrt(al[o_])*R)/R).sum()+c1/2*(AR+BR)+e2/4*(AR*pw**2*X**2/R**2+4*mu*mu*R*R*BR)
    need("tail: exponents",cp[i]>0 and (al[o_]>a0).all() and (mu-a0)*R*R>2.01 and pw*X>=2*a0*R*R+2.01+2*pw and be.min()>mu); need("tail: D>=P beyond R (%.3f)"%(rest/lead),rest*(1+1e-9)<=lead); need("tail: |K|<=Kb",(abs(ck)*np.exp(-be*R*R)).sum()*(1+1e-9)<=BR)
    # q-space: 2 pi E(q) omega^2 >= q^3 l(q)^2, E = sum pp' erfc(q/2 sqrt(alpha)), omega>0
    mq=9.; N=int(round(Q/hq)); sa=1/(2*np.sqrt(al))
    for s in range(0,N,20000):
        q_=hq*np.arange(s,min(s+20000,N)+1); q1,q2=q_[:-1],q_[1:]; hh=(q2-q1)*(1+1e-9); k=hh*hh/8; rr2=np.append(q2,q_[-1]+hh[-1])
        E,eE,_,_,E2=pack(ec(cp,sa,q_,rr2,False),hh); w,ew,_,_,w2=pack(pg(o,0*o,1/(4*b),q_,rr2),hh); L,eL,_,_,L2=pack(pg(l,0*l,1/(4*c),q_,rr2),hh)
        El=np.minimum((E-eE)[:-1],(E-eE)[1:])-k*E2; wl=np.minimum((w-ew)[:-1],(w-ew)[1:])-k*w2; Lu=ends(L)+ends(eL)+k*L2; ra_=2*np.pi*El*wl**2/(q2**3*Lu**2); j=ra_.argmin(); mq=min(mq,ra_[j])
        need("omega>0 and E>0 from q=%.1f"%q_[0],El.min()>0 and wl.min()>0); need("q-inequality from q=%.1f (ratio %.6f at %.3f)"%(q_[0],ra_[j],q_[j]),ra_[j]>=1+1e-9)
    # q>=Q: E >= pL^2 erfc(sL q)(1-rE), omega >= oL exp(-q^2/4bL)(1-rw), |l| <= sum
    i=int(al.argmax()); sL=sa[i]; o_=np.arange(len(al))!=i; rE=(abs(cp[o_])*erfc(sa[o_]*Q)).sum()/(cp[i]*erfc(sL*Q)); rw=(abs(o[:-1])*np.exp(-(1/(4*b[:-1])-1/(4*b[-1]))*Q*Q)).sum()/o[-1]; lu=(abs(l)*np.exp(-Q*Q/(4*c))).sum(); wl=o[-1]*np.exp(-Q*Q/(4*b[-1]))
    gap=2/(4*c[-1])-sL**2-2/(4*b[-1]); need("tail in q (rE %.3f rw %.3f)"%(rE,rw),cp[i]>0 and o[-1]>0 and 0<=rE<.5 and rw<.5 and gap*Q*Q>2.5 and 2*np.pi*cp[i]*erfc(sL*Q)*(1-rE)*wl**2*(1-rw)**2>=Q**3*lu**2*(1+1e-9))
    if verbose: print("   proved: (D-P)/D >= %.2e (at r=%.3f), q-inequality ratio >= 1+%.1e, 1-K(0) >= %.1e"%(ml[0],ml[1],mq-1,float((1-K0).a)))
    return all(ok),cl
def lattice_T(d,shape,N):
    """upper bound of T_per(0) = sum_R T(R), units rs=1"""
    tot=iv.mpf(0)
    for t,x in zip(d['t'],d['d']):
        L2=iv.pi*N if shape=='square' else iv.pi*N/iv.sqrt(3)          # triangular: |R|^2=L'^2(m^2+mn+n^2)>=L'^2(m^2+n^2)/2, L'^2=2 pi N/sqrt3
        y=iv.exp(-ivf(x)*L2); th=1+2*y+2*y**4+2*y**9/(1-y); tot+=ivf(t*x)/iv.pi*th**2
    return tot
def main():
    certs=[]; good=True
    for f in sorted(glob.glob(ROOT+'/certs2d/rs*.json'),key=lambda f:float(re.search(r'rs([\d.]+)\.json',f)[1])):
        d=load(f); ok,cl=check(d); good&=ok; J=cl+ivf(d['eps'])/2*sum((ivf(t)*(1-ivf(x)) for t,x in zip(d['t'],d['d'])),iv.mpf(0))/iv.pi; print("%s %s: eps %s, floor*rs for N=inf %.6f"%("ok    " if ok else "FAILED",os.path.basename(f),float(d['eps']),float(J.a)),flush=True)
        if ok: certs.append((os.path.basename(f)[:-5],d,cl))
    def fermi(N,m):                                  # square cell, Gamma: sum over the m lowest k of |k|^2/2 in units (2 pi/L)^2, exact
        q=sorted(i*i+j*j for i in range(-12,13) for j in range(-12,13)); assert m==0 or q[m-1]<144; return Fr(sum(q[:m]),2)
    rows=[]
    for r in csv.DictReader(open(ROOT+'/cells2d.csv')):
        s=r['instance'].split('/')[1].split('_'); shape,N,rs=s[0],int(s[1]),Fr(s[5]); best=None
        for name,d,cl in certs:
            if d['eps']**2*rs>1: continue
            x=d['eps']**2*rs; v=(cl+ivf(d['eps'])/2*(ivf(sum(d['t']))/iv.pi-lattice_T(d,shape,N)))/ivf(rs)
            if shape=='square': v+=ivf((1-x)*(fermi(N,int(s[3]))+fermi(N,int(s[4])))/N)*4*iv.pi**2/(iv.pi*N*ivf(rs)**2)      # (1-x) T_F, L^2=pi N rs^2
            lo=mp.mpf(v.a)
            if best is None or lo>best[0]: best=(lo,name,float(x))
        fl=float(mp.floor(best[0]*10**7)/10**7); e=float(r['best_energy']) if r['best_energy'] else None; g=float(r['registered']) if r['registered'] else None
        if e is not None and fl>e: print("ABOVE THE BEST ENERGY",r['instance']); good=False
        rows.append([r['instance'],r['best_energy'],r['registered'],"%.7f"%fl,"" if None in (e,g) else "%.1f%%"%(100*(e-g)/abs(e)),"" if e is None else "%.1f%%"%(100*(e-fl)/abs(e)),"new" if g is None else ("yes" if fl>g else "no"),best[1],"%.4f"%best[2]])
    rows.sort(key=lambda r:(float(r[0].split('_')[-1]),r[0])); w=csv.writer(open(ROOT+'/floors2d.csv','w',newline='')); w.writerow(['instance','best_energy','registered','floor','gap_registered','gap','better','certificate','x']); w.writerows(r for r in rows if r[6]!='no')
    print("2D cells: %d checked, %d better, %d not better"%(len(rows),sum(r[6]!='no' for r in rows),sum(r[6]=='no' for r in rows))); print("ALL 2D CERTIFICATES OK" if good else "SOMETHING FAILED"); return good
if __name__=="__main__": sys.exit(0 if main() else 1)
