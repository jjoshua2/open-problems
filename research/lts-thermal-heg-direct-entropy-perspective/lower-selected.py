# Strict directed-interval thermal homogeneous electron gas certificate.
# Derived from detochenko #351723 and moussan #357520 under Apache-2.0.
# New determinant spectral rank-tail lower and directed numerical proof.
import json
def lower_cert():
    """Directed-interval two-scale Theorem A, exact rational cell data; no NumPy."""
    from fractions import Fraction as Q
    from math import factorial
    import json,time
    from mpmath import iv
    iv.dps=55
    I=iv.mpf; pi=iv.pi; sqrt=iv.sqrt; exp=iv.exp; log=iv.ln
    def cosh(x):return (exp(x)+exp(-x))/2
    def v(q):return I(q.numerator)/q.denominator
    def exact(x,upper=False):
     s,m,e,bc=x._mpi_[int(upper)];assert s in (0,1) and m>=0 and bc>=0 and (m==0 or m.bit_length()==bc)
     return Q((-1 if s else 1)*m*(1<<max(e,0)),1<<max(-e,0))
    def low(x):return exact(x)
    def high(x):return exact(x,True)
    def floorq(x,bits=44):return Q(x.numerator*(1<<bits)//x.denominator,1<<bits)
    def upper(x):return v(high(x))
    def lower(x):return v(low(x))
    def need(x):assert x
    def sabs(a,b):
     if a>0 and b>0:return min(low(a),low(b))
     if a<0 and b<0:return min(-high(a),-high(b))
     return Q(0)
    def ball(x):
     if x==0:return I(1)/3
     return (iv.sin(x)-x*iv.cos(x))/(x**3)
    def grid(spec):
     a=Q(0);out=[a]
     for h,e in spec:
      h,e=Q(h),Q(e);m=(e-a)/h;assert m.denominator==1
      out.extend(a+j*h for j in range(1,int(m)+1));a=e
     return out
    n=3/(32*pi);T=(3*pi*pi*n)**(I(2)/3)/2;beta=1/T
    need(T>I('.45') and T<I('.47'))
    MU=Q('.1442485');mu=v(MU);need(MU<=Q('.15'));R=Q('1.393858');gs=Q('.5637661');gK=Q('.7465747');d1=Q('.6875749');d2=Q('.0905746');eps2=Q('.9034455');w0=Q('.0129404')
    # rigorous trapezoid and tail error bound for these moments (see README)
    step=Q(1,50);ks=[step*j for j in range(1,700)]
    f=[1/(1+exp(beta*(v(k)**2/2-mu)))for k in ks]
    g=[sqrt(q*(1-q))for q in f]
    wk=[v(step)*v(k)**2/(2*pi*pi)for k in ks]
    wg=[a*b for a,b in zip(wk,g)];wf=[a*b for a,b in zip(wk,f)]
    eps=I('1e-40')
    # Explicit outward checks for the analytic strip/tail bounds in the proof.
    need((pi*I('.45'))**2/I('.94')-I('.612') > I('1.51'))
    need(1-exp(-I('1.51'))>I('.77'))
    need(exp(I('.612'))/I('.77') < 3 and exp(I('.612')/2)/I('.77') < 2)
    m0=3*exp(5)*6*sqrt(2*pi)
    need(m0<I(10000))
    trap=2*m0/(exp(2*pi*I('.5')/v(step))-1)
    ratio=(1+v(step)/14)**4*exp(-(28*v(step)+v(step)**2)/I('1.88'))
    need(ratio<1)
    tail=3*v(step)*14**4*exp(-I(196)/I('1.88'))/(1-ratio)
    need(trap+tail<eps)
    
    m2=[sum(v(k)**2*x for k,x in zip(ks,ww))/3+eps for ww in (wg,wf)]
    P0=beta/(6*pi*pi)*v(step)*sum(v(k)**4*x for k,x in zip(ks,f))+eps
    z=grid([('.025','4'),('.05','10')]);q=grid([('.0025','1.5'),('.00625','3'),('.025','12'),('.15','45')])
    t0=time.time()
    zs=[z[i+1]-z[i]for i in range(len(z)-1)];qs=[q[i+1]-q[i]for i in range(len(q)-1)]
    sz=[[],[]]
    for zz in z:
     t=v(zz);J=[I(1) if zz==0 else iv.sin(v(k)*t)/(v(k)*t) for k in ks]
     for i,ww in enumerate([wg,wf]):sz[i].append(sum(x*y for x,y in zip(J,ww))+I([-eps.b,eps.b]))
    print('s,K edges',len(z),'elapsed',time.time()-t0,flush=True)
    # Strict eventual thermodynamic upper rank densities and discarded trace mass.
    aa=beta/2;kscut=[Q(j,20)for j in range(24,72)];rho=[];e=[]
    Ktop=Q(4);ht=Q(1,100);tailtop=4*exp(beta*mu)/(2*pi*pi)*exp(-aa*v(Ktop*Ktop))*(v(Ktop)/(2*aa)+1/(4*aa*aa*v(Ktop)))
    bins=[4*v(ht)*v((Q(j+1,100))**2)/(2*pi*pi)/(1+exp(beta*(v(Q(j,100)**2)/2-mu)))for j in range(120,400)]
    need(120*ht==kscut[0] and 400*ht==Ktop)
    for Kcut in kscut:
     rhov=v(Kcut**3)/(3*pi*pi)
     ev=4*exp(beta*mu)/(2*pi*pi)*exp(-aa*v(Kcut*Kcut))*(v(Kcut)/(2*aa)+1/(4*aa*aa*v(Kcut)))
     j=int(Kcut/ht);need(j*ht==Kcut and 120<=j<400)
     evsum=tailtop+sum(bins[j-120:]);ev=ev if high(ev)<high(evsum) else evsum
     r=floorq(high(rhov))+Q(1,1<<44);a=floorq(high(ev))+Q(1,1<<44)
     need(r>high(rhov) and a>high(ev) and r>0 and a>0)
     rho.append(r);e.append(a)
    need(all(a<b for a,b in zip(rho,rho[1:])))
    mass=[max(Q(0),w0-a)for a in e]
    # Pick nonincreasing tangent slopes from the rational majorant hull at w0.
    inds=[];ts=[];r=Q(0);m=Q(0);j0=0
    while j0<len(rho):
     t,j=max(((mass[j]-m)/(rho[j]-r),j)for j in range(j0,len(rho)))
     if t<=0:break
     if ts:need(t<=ts[-1])
     need(t<1)
     inds.append(j);ts.append(t);r=rho[j];m=mass[j];j0=j+1
    need(ts and all(t>0 for t in ts))
    print('rank cutoffs and slopes',[(str(kscut[j]),float(t))for j,t in zip(inds,ts)],flush=True)
    ts.append(Q(0));lam=Q(1);cost=Q(0)
    for p in range(2,11):
     lam+=ts[0]**(p-1)
     cost+=sum((ts[i]**(p-1)-ts[i+1]**(p-1))*e[j]+Q(p-1,p)*(ts[i]**p-ts[i+1]**p)*rho[j] for i,j in enumerate(inds))
    need(lam>1 and cost>0)
    # round tangent multiplier down and volume surcharge up, preserving every bound
    le,ce=lam,cost;lam=floorq(le);cost=floorq(ce)+Q(1,1<<44);need(lam<=le and cost>=ce and lam>1)
    print('multi rank tangent',str(lam),str(cost),flush=True)
    apoly=[]
    def z_integral(A,l,u,p):
     return sum(a*(u**(p+i)-l**(p+i))/(p+i) for i,a in enumerate(A))
    def average(A,j):
     return 3*z_integral(A,z[j],z[j+1],3)/(z[j+1]**3-z[j]**3)
    for i,weight in enumerate([lam*gs,lam*gK]):
     arr=[]
     for j,h in enumerate(zs):
      x,y=sz[i][j],sz[i][j+1]
      if x>0 and y>0:l,r=low(x),low(y)
      elif x<0 and y<0:l,r=-high(x),-high(y)
      else:l=r=Q(0)
      err=high(v(h*h)*m2[i]/8)
      p0,p1=floorq(l-err),floorq(r-err)
      if min(p0,p1)<=0 or (i==1 and z[j]<Q('.2')):
       arr.append((Q(0),Q(0),Q(0)));continue
      slope=(p1-p0)/h;intercept=p0-slope*z[j]
      arr.append(tuple(weight*x for x in [intercept**2,2*intercept*slope,slope*slope]))
     apoly.append(arr)
    aS_poly,aK_poly=apoly
    aS=[average(p,j) for j,p in enumerate(aS_poly)];aK=[average(p,j) for j,p in enumerate(aK_poly)]
    # Precompute exact interval radial Fourier matrix. Reused both scales, no libm.
    def shellmatrix(edge,at):
     return [[ball(v(e*x)) for e in edge]for x in at]
    def transform(coef,mat,edge,norm):
     d=[-coef[0]]+[coef[j-1]-coef[j]for j in range(1,len(coef))]+[coef[-1]]
     wd=[(i,v(dj*edge[i]**3))for i,dj in enumerate(d)if dj and edge[i]]
     return [norm*sum(a*row[i]for i,a in wd)for row in mat]
    def shellmass(coef,edge,norm,p):
     return norm*sum(v(a*(edge[j+1]**p-edge[j]**p))/p for j,a in enumerate(coef))
    # shared directed sine/cosine entries for polynomial transform, and ball for inverse.
    Fz=[];SC=[]
    for x in q:
     row=[];sr=[]
     for e in z:
      if not x or not e:row.append(I(1)/3);sr.append((I(0),I(1)));continue
      a=v(e*x);si,co=iv.sin(a),iv.cos(a);row.append((si-a*co)/a**3);sr.append((si,co))
     Fz.append(row);SC.append(sr)
    Fq=list(zip(*Fz))
    def poly_mass(poly,edge,p):
     return sum(z_integral(A,edge[j],edge[j+1],p) for j,A in enumerate(poly))
    def poly_transform(poly):
     ds=[tuple(-x for x in poly[0])]+[tuple(x-y for x,y in zip(poly[j-1],poly[j]))for j in range(1,len(poly))]+[poly[-1]]
     d=[(i,tuple(v(a)for a in A)) for i,A in enumerate(ds) if any(A)]
     out=[]
     for x,srow in zip(q,SC):
      if not x:out.append(4*pi*v(poly_mass(poly,z,3)));continue
      y=1/v(x);y2=y*y;y3=y2*y;y4=y3*y
      val=I(0)
      for j,A in d:
       r=v(z[j]);si,co=srow[j]
       S1=-r*co*y+si*y2
       S2=-r*r*co*y+2*r*si*y2+2*co*y3
       S3=-r**3*co*y+3*r*r*si*y2+6*r*co*y3-6*si*y4
       val+=A[0]*S1+A[1]*S2+A[2]*S3
      out.append(4*pi*y*val)
     return out
    def poly_ranges(poly):
     F=poly_transform(poly);a0=4*pi*v(poly_mass(poly,z,3));curv=4*pi/3*v(poly_mass(poly,z,5))
     return a0,[(min(low(F[j]),low(F[j+1]))-high(v(h*h)*curv/8),max(high(F[j]),high(F[j+1]))+high(v(h*h)*curv/8))for j,h in enumerate(qs)]
    s0,S=poly_ranges(aS_poly);k0,K=poly_ranges(aK_poly)
    def bound_B(s0,S,k0,K):
     B=[[],[]]
     for j in range(len(qs)):
      l,u=S[j];kl,ku=K[j]
      for k,sg in enumerate([1,-1]):
       a=max(Q(0),2*(low(s0)+(l if sg==1 else -u)+low(k0)-ku))
       b=max(a,2*(high(s0)+(u if sg==1 else -l)+high(k0)-kl))
       B[k].append((a,b))
     return B
    B=bound_B(s0,S,k0,K)
    u=[]
    for j,h in enumerate(qs):
     left=3*ball(v(R*q[j]));right=3*ball(v(R*q[j+1]))
     br=max(Q(0),sabs(left,right)-R*R*h*h/40)
     u.append(max(Q(0),low(beta*2*pi*v(br*br)/v(q[j+1]**2))))
    def choose(B,u,delta):
     C=[[],[]]
     for k in range(2):
      for j,(_,b) in enumerate(B[k]):
       t=u[k][j];c=t/(1+t*b)
       if b:c=min(c,(1-delta)/b)
       c=floorq(c);need(c*b<=1-delta and c/(1-c*b)<=t)
       C[k].append(c)
     return C
    C=choose(B,[u,u],d1)
    dq=[v(q[j+1]**3-q[j]**3)/(6*pi*pi)for j in range(len(qs))]
    vol=[4*pi/3*v(z[j+1]**3-z[j]**3)for j in range(len(zs))]
    def determinant(B,C):
     return sum(dq[j]*log(1-v(C[k][j]*B[k][j][0]))/2 for k in range(2)for j in range(len(qs)))
    def variances(C):
     Csum=[a+b for a,b in zip(*C)];Cdiff=[a-b for a,b in zip(*C)]
     c0=shellmass(Csum,q,1/(2*pi*pi),3)
     c2=shellmass(Csum,q,1/(2*pi*pi),5)/3
     Fs=transform(Cdiff,Fq,q,1/(2*pi*pi));Fk=transform(Csum,Fq,q,1/(2*pi*pi))
     def make(F,sign):
      if sign==-1:F=[-x for x in F]
      return [(max(Q(0),low(c0)+min(low(F[j]),low(F[j+1]))-high(v(h*h)*c2/8)),high(c0)+max(high(F[j]),high(F[j+1]))+high(v(h*h)*c2/8))for j,h in enumerate(zs)]
     return make(Fs,1),make(Fk,-1)
    sigS,sigK=variances(C)
    print('first variance ready',len(qs),'elapsed',time.time()-t0,flush=True)
    det=determinant(B,C)
    # positive Bessel coefficients including explicit j tail, m>12 tail function.
    def bessel(va,ga):
     kap=v(1-d1)/(v(ga*va));t=kap/2
     need(t<I(1)) # S family with actual variance, not needed for K
     coeff=[]
     for m in range(13):
      p=t**m/factorial(m);s=p
      for j in range(1,25):
       p=p*t*t/(j*(j+m));s+=p
      tail=p*t*t/(25*(25+m))/(1-t*t/(26*(26+m)))
      # exact infinite coefficient lies in [partial sum lower, partial+tail upper]
      si=I([s.a,(s+tail).b])
      coeff.append(si*(1 if m==0 else 2*exp(-m*m*v(va)/(2*v(d1)))))
     def mtail(strip=Q(0),power=0):
      # m>=13, cosh(am)<=e^(am); I_m bound with e^(t^2).
      r=t*exp(v(strip)-27*v(va)/(2*v(d1)))/14
      if power:r*=v(Q(14,13)**power)
      need(r<I(1))
      return upper(2*exp(t*t)*t**13/factorial(13)*exp(-169*v(va)/(2*v(d1))+13*v(strip))*13**power/(1-r))
     return kap,coeff,mtail
    # rigorous trapezoid bound for M_K at variance upper.
    def mk(va):
     h=Q(1,4);G=Q(15);sd=sqrt(v(va));kap=v(1-d1)/(v(gK*va))
     val=sum(exp(-v(d1)*v(h*j)**2/2-kap*(1-iv.cos(sd*v(h*j))))for j in range(-60,61))*v(h)/sqrt(2*pi)
     # strip Im g<=2 bound, absolute normalised integral m0
     m0=exp(2*v(d1)+kap*(cosh(2*sd)-1))/sqrt(v(d1))
     terr=2*m0/(exp(4*pi/v(h))-1)
     a=G+h;tail=2*v(h)*exp(-v(d1*a*a)/2)/(1-exp(-v(d1*(2*a*h+h*h))/2))/sqrt(2*pi)
     return val+terr+tail
    termK=I(0);termS=I(0);b2=[];b2poly=[];sdat=[]
    for j in range(len(zs)):
     sl,sh=sigK[j]
     if aK[j] and sl>0:
      aa=2*pi/sqrt(v(sh));tailmono=2*exp(-v(d1)*aa*aa/2)/(v(d1)*aa*sqrt(2*pi))
      Msh=mk(sh);M=Msh+tailmono;lm=log(M);w=max(high(v(sl)*lm),high(v(sh)*lm))
      # At the exact endpoints mk is directly an upper, no tailmono needed.
      w=min(w,max(high(v(sl)*log(mk(sl))),high(v(sh)*log(Msh)))+(sh-sl)**2/(16*sl))
     elif aK[j]:
      # dropping nonpositive cosine gives M<=delta^-1/2 for all sigma.
      w=high(v(sh)*log(1/sqrt(v(d1))))
     else:w=Q(0)
     termK+=vol[j]*2*v(aK[j])/(v(1-d1))*v(w)
     sl,sh=sigS[j]
     if not aS[j]:b2.append(Q(0));b2poly.append((Q(0),Q(0),Q(0)));sdat.append(None);continue
     need(sl>0)
     # Perspective convexity: v log M(v,t)+(v/2)log v convex; endpoint
     # interpolation error <=(sh-sl)^2/(16 sl).
     endpoints=[]
     for va in (sl,sh):
      kap,co,mtail=bessel(va,gs);tail=mtail()
      N0=sum(co)+I([0,tail.b]);need(N0>0)
      L0=-log(v(d1))/2-kap+log(N0)
      endpoints.append((va,co,N0,high(v(va)*L0)))
     err=(sh-sl)**2/(16*sl)
     constS=max(x[3] for x in endpoints)+err
     termS+=vol[j]*2*v(aS[j])/(v(1-d1))*v(constS)
     # v log ratio <= sh log[1-sum_m c_m(1-cos mt)], coefficient
     # c_m is min of lower endpoint normalized masses, with scale va/sh.
     coeff=[max(Q(0),floorq(min(low(v(va/sh)*co[m]/N0)for va,co,N0,_ in endpoints)))for m in range(1,13)]
     need(sum(coeff)<Q(1,2))
     co=[v(1-sum(coeff))]+list(map(v,coeff));N0=I(1);tail=I(0);tstrip=I(0)
     curv=sum(m*m*c for m,c in enumerate(co))
     b=max(Q(0),floorq(low(v(eps2*aS[j]*sh/(1-d1))*curv)))
     b2.append(b);b2poly.append(tuple(p*b/aS[j] for p in aS_poly[j]));sdat.append((co,tail,N0,tstrip,sh))
    print('first scale lower',-3/(5*v(R))-2*pi/5*n*v(R*R)+mu-2*T/n*P0-T/n*(det+termK+termS),'elapsed',time.time()-t0,flush=True)
    # second scale
    b0,Bs=poly_ranges(b2poly)
    zero=[(Q(0),Q(0))]*len(qs);B2=bound_B(b0,Bs,I(0),zero)
    rest=[[max(Q(0),u[j]-C[k][j]/(1-C[k][j]*B[k][j][1]))for j in range(len(qs))]for k in range(2)]
    C2=choose(B2,rest,d2)
    for k in range(2):
     for j in range(len(qs)):
      need(C[k][j]/(1-C[k][j]*B[k][j][1])+C2[k][j]/(1-C2[k][j]*B2[k][j][1])<=u[j])
    sig2,_=variances(C2);det2=determinant(B2,C2);term2=I(0)
    for j,b in enumerate(b2):
     if not b:continue
     sl,sh=sig2[j];need(sl>0)
     co,tail,N0,tstrip,sh1=sdat[j]
     # coefficient tail is simultaneous bound for full complex strip.
     s=I('1.2');Nstrip=sum(c*cosh(s*m) for m,c in enumerate(co))+tstrip
     need(Nstrip-co[0] < co[0]) # zeros excluded in strip
     # Same perspective convexity applied to the fixed real positive
     # R(t)=sum co_m cos(mt) second-scale kernel.
     def evalM2(va):
      power=v((1-d2)*aS[j]*sh1/(b*va*(1-d1)))
      h=Q(1,5);G=Q(24);sd=sqrt(v(va));tot=I(0)
      for g0 in range(121):
       theta=sd*v(h*g0);cc=[I(1),iv.cos(theta)]
       for m in range(2,len(co)):cc.append(2*cc[1]*cc[-1]-cc[-2])
       Nt=sum(c*x for c,x in zip(co,cc));need(Nt>0)
       rr=I([Nt.a,min(Nt.b,I(1))])
       tot+=exp(-v(d2)*v(h*g0)**2/2+power*log(rr))*(1 if g0==0 else 2)
      val=tot*v(h)/sqrt(2*pi)
      aa=v(min(floorq(low(s/sd))-Q(1,1<<44),Q(2)));need(aa>0 and high(aa*sd)<=Q('1.2'))
      Nlocal=sum(c*cosh(aa*sd*m) for m,c in enumerate(co));m0=exp(v(d2)*aa*aa/2)*Nlocal**power/sqrt(v(d2));terr=2*m0/(exp(2*pi*aa/v(h))-1)
      a=G+h;tailg=2*v(h)*exp(-v(d2*a*a)/2)/(1-exp(-v(d2*(2*a*h+h*h))/2))/sqrt(2*pi)
      return high(v(va)*log(val+terr+tailg))
     w=max(evalM2(sl),evalM2(sh))+(sh-sl)**2/(16*sl)
     term2+=vol[j]*2*v(b)/(v(1-d2))*v(w)
     print('second',j,'elapsed',time.time()-t0,flush=True)
    const=-3/(5*v(R))-2*pi/5*n*v(R*R);ideal=mu-2*T/n*P0
    res=const+ideal-T/n*(det+termK+termS+det2+term2+v(cost))
    print('strict directed lower interval',res,'elapsed',time.time()-t0,flush=True)
    need(res>I('-0.820293'))
    return None

if __name__=='__main__':lower_cert()
