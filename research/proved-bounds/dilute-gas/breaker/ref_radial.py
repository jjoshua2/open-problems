"""Referee program 2: own strict check of D(r)>=P(r), |K|<=Kb (3D and 2D) and, in 2D, q^3 l^2 <= 2 pi E w^2.
Method (different from the author's): mean value form on adaptively refined cells [c-d,c+d]:
  f(r) >= f(c)-|f'(c)|d-(d^2/2) sup|f''|, sup|f''| bounded term by term with monotone pieces; cost terms by monotone end points.
A cell that fails is cut in 4; nothing is accepted by sampling.  Rounding: each sum pays 5e-13 * sum |terms|.
Head r<=R0 and tail r>=R1 by asymptotics.  usage: ref_radial.py file.json [scale_eps]   (scale_eps=1.2 must fail)"""
import json,sys,math
import numpy as np
from scipy.special import erfc
import mpmath as mp
mp.mp.dps=40
RND=5e-13; SP=math.sqrt(math.pi)
def load(path):
    c=json.load(open(path),parse_float=lambda s:mp.mpf(s)); p=c["p"]
    j=max(range(len(p)),key=lambda i:abs(p[i])); p[j]+=1-sum(p); return c
def prod(u,x,v,y):
    C=[];E=[]
    for ui,xi in zip(u,x):
        for vj,yj in zip(v,y): C.append(ui*vj); E.append(xi*yj/(xi+yj))
    return C,E
def merge(C,E):
    """merge equal exponents (i,j)<->(j,i)"""
    d={}
    for c,e in zip(C,E):
        k=mp.nstr(e,30); d[k]=(d[k][0]+c,e) if k in d else (c,e)
    v=sorted(d.values(),key=lambda t:t[1]); return [t[0] for t in v],[t[1] for t in v]
def F(L): return np.array([float(x) for x in L])
def gsum(C,X,c,lo,hi):
    """sum C e^{-X r^2}: value and |first derivative| at c, sup|second derivative| on [lo,hi], sum|terms|"""
    v=np.zeros_like(c);d1=np.zeros_like(c);m2=np.zeros_like(c);s=np.zeros_like(c);s1=np.zeros_like(c)
    for a,x in zip(C,X):
        e=a*np.exp(-x*c*c); v+=e; s+=abs(e); t=2*x*c*e; d1-=t; s1+=abs(t)
        m2+=abs(a)*np.exp(-x*lo*lo)*np.maximum(2*x,4*x*x*hi*hi-2*x)
    return v,np.abs(d1)+RND*s1,m2,s
def g2sum(C,X,c,lo,hi):
    """sum C (1-X r^2) e^{-X r^2} (2D Laplacian type): f'=-2X r(2-X r^2)e, f''=e*(-4X+10... ) bounded termwise"""
    v=np.zeros_like(c);d1=np.zeros_like(c);m2=np.zeros_like(c);s=np.zeros_like(c);s1=np.zeros_like(c)
    for a,x in zip(C,X):
        e=a*np.exp(-x*c*c); u=x*c*c; v+=e*(1-u); s+=abs(e)*(1+u); d1+=e*(-2*x*c)*(2-u); s1+=abs(e)*2*x*c*(2+u)
        # f=(1-u)e^{-u}, u=x r^2: f_u=(u-2)e^{-u}, f_uu=(3-u)e^{-u}; f''=2x f_u+4x u f_uu = x e^{-u}(-4+2u+12u-4u^2)
        U=x*hi*hi; m2+=abs(a)*x*np.exp(-x*lo*lo)*(4+14*U+4*U*U)
    return v,np.abs(d1)+RND*s1,m2,s
def csum(C,X,c,lo,hi):
    """sum C erfc(sqrt(X) r)/r"""
    v=np.zeros_like(c);d1=np.zeros_like(c);m2=np.zeros_like(c);s=np.zeros_like(c);s1=np.zeros_like(c)
    for a,x in zip(C,X):
        q=math.sqrt(x); e=erfc(q*c); g=2*q/SP*np.exp(-x*c*c); t=a*e/c; v+=t; s+=abs(t); t=a*(e/c**2+g/c); d1-=t; s1+=abs(t)
        gl=2*q/SP*np.exp(-x*lo*lo); m2+=abs(a)*(2*erfc(q*lo)/lo**3+2*gl/lo**2+2*x*gl)
    return v,np.abs(d1)+RND*s1,m2,s
def run(path,scale=1.0,quiet=False):
    c=load(path); dim=2 if "l" in c else 3; eps=c["eps"]*mp.mpf(scale); a,b,p,o=c["a"],c["b"],c["p"],c["o"]
    tau,pw,eta,mu=(c[k] for k in ("tau","pw","eta","mu")); pi=mp.pi; n=3/(4*pi) if dim==3 else 1/pi; h=mp.mpf(dim)/2
    assert min(a+b)>0 and tau>0 and pw>2 and 0<eta<1 and mu>0
    DC,DX=merge(*prod(p,a,p,a)); KC,KX=merge(*prod(o,b,o,b)); KC=[k*(x/pi)**h for k,x in zip(KC,KX)]
    K0=mp.fsum(KC); w0=mp.fsum(d*2*mp.sqrt(x/pi) for d,x in zip(DC,DX)); res={}
    if dim==3:
        LC,LX=prod(p,a,o,b); LC=[mp.sqrt(4*pi)*l*(x/pi)**h for l,x in zip(LC,LX)]; L0=mp.sqrt(4*pi)*mp.fsum(o); assert L0>=0
        c1=float(eps*n*L0)*(1+1e-12); TC=TX=None; Labs=float(mp.fsum(abs(x) for x in LC))
    else:
        l,cc,t,dd=c["l"],c["c"],c["t"],c["d"]; assert min(t)>=0 and min(cc+dd)>0
        LC=[x*y/pi*4*y for x,y in zip(l,cc)]; LX=cc      # L=-Lap sum l_m (c_m/pi)e^{-c_m r^2}=sum l_m(c_m/pi)4c_m(1-c_m r^2)e^{..}
        TC=[x*y/pi for x,y in zip(t,dd)]; TX=dd; c1=float(2*eps*n*mp.fsum(t))*(1+1e-12); Labs=float(mp.fsum(abs(x) for x in LC)+mp.fsum(TC))
    ok_K0=K0<=1; e=float(eps)*(1+1e-12); e2=float(eps)**2/4*(1+1e-12); T,P,H,M=map(float,(tau,pw,eta,mu))
    kb=lambda r:(1-H)*np.exp(-(r/T)**P)+H*np.exp(-M*r*r)
    fDC,fDX,fKC,fKX,fLC,fLX=map(F,(DC,DX,KC,KX,LC,LX)); fTC,fTX=(F(TC),F(TX)) if dim==2 else (None,None)
    def cell(ce,d):
        lo,hi=ce-d,ce+d; v,d1,m2,s=csum(fDC,fDX,ce,lo,hi); Dl=v-d1*d-m2*d*d/2-RND*s
        if dim==3: v2,x1,x2,s2=gsum(fLC,fLX,ce,lo,hi)
        else:
            v2,x1,x2,s2=g2sum(fLC,fLX,ce,lo,hi); u=gsum(fTC,fTX,ce,lo,hi); v2=v2+u[0]; x1=x1+u[1]; x2=x2+u[2]; s2=s2+u[3]
        Lu=np.maximum(v2+x1*d+x2*d*d/2+RND*s2,0); kl,kh=kb(hi)*(1-1e-13),kb(lo)*(1+1e-13)       # kb decreasing: kl<=Kb<=kh on the cell
        ul,uh=(lo/T)**P,(hi/T)**P
        t1=P*uh*np.maximum(P*uh-(P+1),0)/lo**2*np.exp(-ul) if dim==3 else P*P*uh*np.maximum(uh-1,0)/lo**2*np.exp(-ul)
        t2=np.maximum(4*M*M*hi*hi-(6 if dim==3 else 4)*M,0)*np.exp(-M*lo*lo); lap=((1-H)*t1+H*t2)*(1+1e-12)
        # 1-(1+k)^(-1/2) written without cancellation
        s_=np.sqrt(1+kh); one=kh/(s_*(1+s_))
        Pu=c1*one*(1+1e-13)+e*Lu/np.sqrt(1+kl)*(1+1e-13)+e2*lap/(1+kl)
        k,k1,k2,ks=gsum(fKC,fKX,ce,lo,hi); Ku=np.abs(k)+k1*d+k2*d*d/2+RND*ks
        return Dl-Pu, kl-Ku, v, Pu, kb(ce), np.abs(k)
    # exact-ish margins at points in 40 digits
    def exact(r):
        r=mp.mpf(r); Dv=mp.fsum(d*mp.erfc(mp.sqrt(x)*r) for d,x in zip(DC,DX))/r; kbv=(1-eta)*mp.exp(-(r/tau)**pw)+eta*mp.exp(-mu*r*r); u=(r/tau)**pw
        if dim==3: Lv=mp.fsum(l_*mp.exp(-x*r*r) for l_,x in zip(LC,LX)); lap=(1-eta)*mp.exp(-u)/r**2*pw*u*(pw*u-pw-1)+eta*(4*mu**2*r*r-6*mu)*mp.exp(-mu*r*r)
        else:
            Lv=mp.fsum(l_*(1-x*r*r)*mp.exp(-x*r*r) for l_,x in zip(LC,LX))+mp.fsum(t_*mp.exp(-x*r*r) for t_,x in zip(TC,TX))
            lap=(1-eta)*mp.exp(-u)/r**2*pw*pw*u*(u-1)+eta*(4*mu**2*r*r-4*mu)*mp.exp(-mu*r*r)
        g=1/mp.sqrt(1+kbv); C1=eps*n*L0 if dim==3 else 2*eps*n*mp.fsum(t); Pv=C1*(1-g)+eps*g*max(Lv,0)+eps**2/4*max(lap,0)/(1+kbv)
        Kv=mp.fsum(k*mp.exp(-x*r*r) for k,x in zip(KC,KX)); return (Dv-Pv)/Dv,(kbv-abs(Kv))/kbv,Dv,Pv,kbv,Kv,Lv
    R0,R1=2e-3,(11.0 if dim==3 else 16.0); ce=[];w=5e-4
    N=int(round((R1-R0)/w)); C_=R0+(np.arange(N)+.5)*(R1-R0)/N; d=np.full(N,(R1-R0)/N/2*(1+1e-9)); ncell=0; mind=1; fail=None
    bestD=(9,0);bestK=(9,0)
    while len(C_):
        nxt=[];nd=[]
        for i in range(0,len(C_),200000):
            cc_,dd_=C_[i:i+200000],d[i:i+200000]; A,B,Dv,Pu,kbv,ka=cell(cc_,dd_); good=(A>0)&(B>0); ncell+=len(cc_)
            if good.any():
                rel=(A/Dv)[good]; j=rel.argmin(); bestD=min(bestD,(rel[j],cc_[good][j])); rel=(B/kbv)[good]; j=rel.argmin(); bestK=min(bestK,(rel[j],cc_[good][j])); mind=min(mind,dd_[good].min())
            if (~good).any():
                b_=~good; q=dd_[b_]/4; nxt+= [cc_[b_]+k*q for k in (-3,-1,1,3)]; nd+=[q*(1+1e-9)]*4
        C_=np.concatenate(nxt) if nxt else np.zeros(0); d=np.concatenate(nd) if nd else np.zeros(0)
        if len(d) and d.min()<1e-8 or len(C_)>6e6: fail=(len(C_),C_[0],C_[len(C_)//2]); break
    res["cells"]=(ncell,mind)
    # true minimal relative margins on a grid of 40000 points, then in 40 digits around the minimum
    g=np.concatenate([np.geomspace(R0,.3,20000),np.linspace(.3,R1,107001)]); A,B,Dv,Pu,kbv,ka=cell(g,np.zeros_like(g)); rD=A/Dv; rK=B/kbv
    iD=[i for i in range(1,len(g)-1) if rD[i]<=rD[i-1] and rD[i]<rD[i+1]]; iK=[i for i in range(1,len(g)-1) if rK[i]<=rK[i-1] and rK[i]<rK[i+1]]
    iD=sorted(iD,key=lambda i:rD[i])[:4]; iK=sorted(iK,key=lambda i:rK[i])[:3]
    res["minD"]=[(round(float(g[i]),4),float(mp.nstr(exact(g[i])[0],4))) for i in iD]; res["minK"]=[(round(float(g[i]),4),float(mp.nstr(exact(g[i])[1],4))) for i in iK]
    # rounding of the double evaluation at 60 random points
    rng=np.random.default_rng(5); q=rng.uniform(.01,R1,60); z=cell(q,np.zeros_like(q)); dev=max(abs(float(exact(x)[0]-(1-mp.mpf(P_)/mp.mpf(D_)))) for x,P_,D_ in zip(q,z[3],z[2]))
    res["dev_float"]=dev
    # head r<=R0: D>=1/r-w0 (w has transform>=0), curvature term is 0 there, L bounded by sum|terms|
    # |L(r)|<=|L(0)|+sum|c|(|e^{-xr^2}-1| or |(1-xr^2)e^{-xr^2}-1|) with 1-e^{-u}<=u, |1-(1-u)e^{-u}|<=2u
    Lh=abs(mp.fsum(LC)+(mp.fsum(TC) if dim==2 else 0))+mp.mpf(R0)**2*(2*mp.fsum(abs(x)*y for x,y in zip(LC,LX))+(mp.fsum(x*y for x,y in zip(TC,TX)) if dim==2 else 0))
    head= pw*(mp.mpf(R0)/tau)**pw<pw+1 and (R0/tau)**pw<1 and 4*mu**2*mp.mpf(R0)**2<4*mu and 1/mp.mpf(R0)-w0 > c1+eps*Lh
    res["head"]=(float(1/mp.mpf(R0)-w0),float(c1+eps*Lh))
    kpp=mp.fsum(2*k*x for k,x in zip(KC,KX)); M4=mp.fsum(abs(k)*12*x*x for k,x in zip(KC,KX))      # |K''''|<=sum|k|x^2 12 (max at r=0)
    # K(0)-K(r)>=kpp r^2/2-M4 r^4/24 ; 1-Kb<=(1-eta)(r/tau)^p+eta mu r^2 ; p>2 so the quotient by r^2 is worst at R0; K>0 there
    r0=mp.mpf(R0); headK= ok_K0 and kpp/2-M4*r0**2/24-(1-eta)*r0**(pw-2)/tau**pw-eta*mu>0 and K0-kpp*r0**2/2-M4*r0**4/24>0
    # tail r>=R1: everything relative to the slowest term of D
    r=mp.mpf(R1); al=DX[0]; T0=DC[0]*mp.erfc(mp.sqrt(al)*r)/r; assert DC[0]>0 and all(x>al for x in DX[1:])
    neg=mp.fsum(abs(d_)*mp.erfc(mp.sqrt(x)*r)/r for d_,x in zip(DC[1:],DX[1:])); u=(r/tau)**pw
    kbr=(1-eta)*mp.exp(-u)+eta*mp.exp(-mu*r*r)     # 1-g<=Kb/2
    cost=(eps*n*(L0 if dim==3 else 2*mp.fsum(t)))*kbr/2; mono=(mu-al)*r*r>2 and pw*u>=2*al*r*r+4+4*pw and u>4      # e^{-u}u^2/r^2 against e^{-al r^2}/r^2
    if dim==3:
        cost+=eps*mp.fsum(abs(x)*mp.exp(-y*r*r) for x,y in zip(LC,LX)); mono=mono and all((y-al)*r*r>1 for y in LX); lapt=(1-eta)*mp.exp(-u)/r**2*(pw*u)**2+eta*4*mu**2*r*r*mp.exp(-mu*r*r)
        res["tailL"]=None
    else:
        lapt=(1-eta)*mp.exp(-u)/r**2*(pw*u)**2+eta*4*mu**2*r*r*mp.exp(-mu*r*r); i0=min(range(len(LX)),key=lambda i:LX[i]); c0=LX[i0]
        big=LC[i0]*(c0*r*r-1)*mp.exp(-c0*r*r); rest=mp.fsum(abs(x)*(y*r*r-1)*mp.exp(-y*r*r) for i,(x,y) in enumerate(zip(LC,LX)) if i!=i0)+mp.fsum(x*mp.exp(-y*r*r) for x,y in zip(TC,TX))
        mono=mono and LC[i0]>0 and all(y>c0 for i,y in enumerate(LX) if i!=i0) and min(TX)>c0 and c0*r*r>2; res["tailL"]=float(rest/big); mono=mono and rest<big
    cost+=eps**2/4*lapt; res["tail"]=(float(neg/T0),float(cost/T0)); tail=bool(mono and neg+cost<T0)
    # tail |K|<=Kb : Kb>=eta e^{-mu r^2}
    tk=mp.fsum(abs(k)*mp.exp(-(x-mu)*r*r) for k,x in zip(KC,KX))/eta; tailK=min(KX)>mu and tk<1; res["tailK"]=float(tk)
    good=fail is None and bool(head) and bool(headK) and tail and bool(tailK)
    if dim==2:       # q^3 l^2 <= 2 pi E w^2
        def qcell(ce,d):
            lo,hi=ce-d,ce+d; E=np.zeros_like(ce);E1=np.zeros_like(ce);E2=np.zeros_like(ce);Es=np.zeros_like(ce)
            for a_,x in zip(fDC,fDX):
                k=1/(2*math.sqrt(x)); t=a_*erfc(k*ce); E+=t;Es+=abs(t); E1-=a_*2*k/SP*np.exp(-(k*ce)**2); E2+=abs(a_)*4*k**3*hi/SP*np.exp(-(k*lo)**2)
            fo,fb,fl,fc=map(F,(o,b,l,cc)); W=gsum(fo,.25/fb,ce,lo,hi); L_=gsum(fl,.25/fc,ce,lo,hi)
            El=E-np.abs(E1)*d*(1+1e-10)-E2*d*d/2-RND*Es*2; wl=np.maximum(np.abs(W[0])-W[1]*d-W[2]*d*d/2-RND*W[3],0); lu=np.abs(L_[0])+L_[1]*d+L_[2]*d*d/2+RND*L_[3]
            return 2*math.pi*El*wl**2*(1-1e-12)-hi**3*lu**2*(1+1e-12), 2*math.pi*E*W[0]**2
        Q=30.0; N=60000; C_=(np.arange(N)+.5)*Q/N; d=np.full(N,Q/N/2*(1+1e-9)); nq=0; bq=(9,0); qf=None
        while len(C_):
            A,Bq=qcell(C_,d); g_=A>0; nq+=len(C_); 
            if g_.any(): rel=(A/Bq)[g_]; j=rel.argmin(); bq=min(bq,(float(rel[j]),float(C_[g_][j])))
            b_=~g_; q_=d[b_]/4; C_=np.concatenate([C_[b_]+k*q_ for k in (-3,-1,1,3)]); d=np.concatenate([q_*(1+1e-9)]*4)
            if len(d) and d.min()<1e-8 or len(C_)>4e6: qf=(len(C_),C_[0]); break
        q=mp.mpf(Q); am=max(DX); jm=max(range(len(DX)),key=lambda i:DX[i]); bm=max(range(len(b)),key=lambda i:b[i]); e0=DC[jm]*mp.erfc(q/(2*mp.sqrt(am)))
        er=mp.fsum(abs(x)*mp.erfc(q/(2*mp.sqrt(y))) for i,(x,y) in enumerate(zip(DC,DX)) if i!=jm)/e0; ow=mp.fsum(abs(x)*mp.exp(-q*q/4*(1/y-1/b[bm])) for i,(x,y) in enumerate(zip(o,b)) if i!=bm)/abs(o[bm])
        cm=max(cc); lt=mp.fsum(abs(x)*mp.exp(-q*q/4*(1/y-1/cm)) for x,y in zip(l,cc))
        rat=q**3*lt**2*mp.exp(-q*q/(2*cm))/(2*pi*e0*(1-er)*(o[bm]*(1-ow))**2*mp.exp(-q*q/(2*b[bm]))) if er<1 and ow<1 else mp.mpf(9)
        # ratio decreasing: exponent 1/(2cm)-1/(2bm)-1/(4am) times q^2 beats q^4 (erfc(z)>=2/sqrt(pi) e^{-z^2}/(z+sqrt(z^2+2)))
        dec=(1/(2*cm)-1/(2*b[bm])-1/(4*am))*q*q>mp.mpf(5)/2; res["q"]=(nq,bq,float(er),float(ow),float(rat),bool(dec),qf); good=good and qf is None and er<1 and ow<1 and rat<1 and dec and DC[jm]>0
    if not quiet: print(path.split("/")[-2],path.split("/")[-1],"scale",scale,"PASS" if good else "FAIL",dict(K0ok=bool(ok_K0),head=bool(head),headK=bool(headK),tail=tail,tailK=bool(tailK),fail=fail),res,flush=True)
    return good
if __name__=="__main__":
    sc=float(sys.argv[-1]) if len(sys.argv)>2 and not sys.argv[-1].endswith("json") else 1.0
    fs=[f for f in sys.argv[1:] if f.endswith("json")]; r=[run(f,sc) for f in fs]; print("ALL PASS" if all(r) else "NOT ALL PASS",sum(r),"of",len(r))
