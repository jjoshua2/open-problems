"""Thermal homogeneous electron gas, rs=2. See README for the variational argument.
Builds on detochenko's Theorem B, #351723, Apache-2.0. New interval implementation
with Fourier, entropy and trace corrections, by @moussan with Codex.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from functools import lru_cache
import json

from mpmath import iv

iv.dps = 110
I = iv.mpf
pi, sqrt, exp, log = iv.pi, iv.sqrt, iv.exp, iv.ln
n = 3/(32*pi)
T = (3*pi**2*n)**(I(2)/3)/2


def check(condition):
    if not condition:
        raise ArithmeticError("certificate inequality failed")


def v(q):
    return I(q.numerator)/q.denominator


def p32(x):
    return x*sqrt(x)


# Gaussian sums are dictionaries indexed by the EXACT rational exponent
# of exp(-p |x|^2). Coefficients are intervals.
def add(*fs):
    d = {}
    for f2 in fs:
        for p, a in f2.items():
            d[p] = d.get(p, 0)+a
    return d


def mul(f1, f2):
    d = {}
    for p, a in f1.items():
        for q, b in f2.items():
            d[p+q] = d.get(p+q, 0)+a*b
    return d


def scale(a, f2):
    return {p: a*b for p, b in f2.items()}


@lru_cache(maxsize=200000)
def weight(p,m):
    x = pi/v(p)
    if m == -1:
        return 2*x
    if m == 0:
        return p32(x)
    check(m == 2)
    return p32(x)*3/(2*v(p))


def integrate(f2, m=0):
    return sum(a*weight(p, m) for p, a in f2.items())


# positive minus negative in momentum space, k^2 exponents
def kernel(f2):
    return {1/(4*p): a/p32(4*pi*v(p)) for p, a in f2.items()}


def density(f2):
    return sum(kernel(f2).values())


def maximum(f2):
    a, b = sorted(f2)
    c, d = f2[a], -f2[b]
    check(a > 0 and c > d and d > 0)
    x = c*v(a)/(d*v(b))
    if x > 1:
        return c-d
    check(x < 1)
    return c*v(1-a/b)*x**v(a/(b-a))


def moments(f2, last):
    a, b = sorted(f2)
    powers = [None]
    for m in range(1, last+1):
        powers.append(sum(comb(m, i)*f2[a]**(m-i)*f2[b]**i/
                          p32(4*pi*v((m-i)*a+i*b)) for i in range(m+1)))
    return powers


def ideal(f2):
    a, b = sorted(f2)
    K = kernel(f2)
    kinetic = sum(3*c/(4*v(p)) for p,c in zip(f2,K.values()))
    y = -f2[b]/f2[a]
    flnf = log(f2[a])*sum(K.values()) - 2*v(a)*kinetic
    for j in range(1, 91):
        z = sum(c/p32(4*pi*v(p+j*(b-a))) for p,c in f2.items())
        check(z > 0)
        flnf -= z*y**j/j
    return kinetic + T*(flnf-sum(K.values())) - integrate(mul(K,K),-1)/2


def shift(f2):
    return {(p,Q(0)): c for p,c in f2.items()}


def chain(*factors, ends=False, gradient=False):
    """Cycle trace or diagonal kernel. Exponents (u,v) mean u|x|²+v|x-r|².
    gradient=True inserts x_0 dot x_1 into a centred trace."""
    m = len(factors)
    out = {}
    for links in product(KY, repeat=m+int(ends)):
        base = I(1)
        for p in links:
            base *= KY[p]
        for fields in product(*factors):
            M = [[Q(0)]*m for _ in range(m)]
            rhs = [Q(0)]*m
            a, c = base, Q(0)
            for i, (u,w) in enumerate(fields):
                a *= factors[i][u,w]
                M[i][i] += u+w
                rhs[i] += w
                c += w
            for i,p in enumerate(links):
                j = (i+1) % m
                if ends and i >= m-1:
                    k = (m-1 if i == m-1 else 0)
                    M[k][k] += p
                    rhs[k] += p
                    c += p
                else:
                    M[i][i] += p
                    M[j][j] += p
                    M[i][j] -= p
                    M[j][i] -= p
            if gradient:
                check(c == 0 and m >= 2)
                rhs[int(gradient)] = Q(1)
            det = Q(1)
            for k in range(m):
                pivot = M[k][k]
                check(pivot > 0)
                det *= pivot
                for i in range(k+1, m):
                    z = M[i][k]/pivot
                    for j in range(k+1, m):
                        M[i][j] -= z*M[k][j]
                    rhs[i] -= z*rhs[k]
                if not gradient:
                    c -= rhs[k]**2/pivot
            if gradient:
                for k in reversed(range(m)):
                    rhs[k] = (rhs[k]-sum(M[k][j]*rhs[j] for j in range(k+1, m)))/M[k][k]
                a *= 3*v(rhs[0])/2
            check(c >= 0)
            out[c] = out.get(c,0) + a*p32(pi**m/v(det))
    return out


def trace(*fs, gradient=False):
    return chain(*(shift(z) for z in fs), gradient=gradient)[Q(0)]


def tilted(f2):
    A = shift(f2)
    return chain(A,ends=True), chain(A,A,ends=True)


# Subtract a certified kinetic saving, using the truncated Sylvester series.
def saving(L, lam):
    # Exact Sylvester denominator series. d[i,j] = coeff[i,j]/4**(i+j).
    R = 24
    cat = [comb(2*i,i)//(i+1) for i in range(2*R)]
    coeff = [[sum(cat[a+b]*cat[i+j-a-b] for a in range(i+1) for b in range(j+1))
              for j in range(R)] for i in range(R)]
    B = []
    a, b = sorted(X)
    for m in range(1, R+1):
        d = (L/4)**(m-1)
        for j in range(m+1):
            p = j*a+(m-j)*b
            B.append((p,d*comb(m,j)*X[a]**j*X[b]**(m-j),m-1))
    hhat = {1/(4*p): c*p32(pi/v(p)) for p,c in h.items()}
    HH = mul(hhat,hhat)
    norm = integrate(HH,2)/(2*pi)**3
    mass = corr = I(0)
    # Spatial mean and standard deviation in measure |grad h|^2/J.
    def avg(z):
        return integrate(mul(dh2,z),2)/norm
    mid = scale(1/ny,add(d2,d3,scale((2-lam)/(2*(1-lam)),d4)))
    spread = scale(lam/(2*(1-lam)*ny),d4)
    mean = avg(scale(1/ny,add(d2,d3,d4,d5)))
    err0 = sqrt(avg(mul(spread,spread)))
    err = sqrt(avg(mul(mid,mid))-avg(mid)**2)+err0
    # Fourier multiplier of grad h times the midpoint function.
    gh = {}
    for p,c in h.items():
        for t,e in mid.items():
            u=p+t
            r=1/(4*u)
            gh[r]=gh.get(r,0)+c*e*v(p/u)*p32(pi/v(u))
    GH=mul(gh,hhat)
    mass0 = corr0 = cross0 = I(0)
    for idx,(p,a,i) in enumerate(B):
        for m,(q,b,j) in enumerate(B[:idx+1]):
            val = a*b*coeff[i][j]*(1 if idx == m else 2)/p32(4*pi*v(p+q))
            mass += val
            u = p*q/(p+q)
            corr += val*sum(c*weight(r+u,2) for r,c in HH.items())/(2*pi)**3
            if max(i,j)<6:
                mass0 += val
                corr0 += val*sum(c*weight(r+u,2) for r,c in HH.items())/(2*pi)**3
                cross0 += val*sum(c*weight(r+u,2) for r,c in GH.items())/(2*pi)**3
    G = mass*norm-corr
    G0 = mass0*norm-corr0
    check(G > G0 > 0 and corr > corr0 > 0)
    D = ((1+mean)*G + avg(mid)*corr0 - cross0
         -err0*sqrt(G0*corr0)-err*sqrt((G-G0)*(corr-corr0)))/sqrt(G)
    print('Palm mean excess, standard deviation bound',mean,err,flush=True)
    check(D > 0)
    return ny*D**2/8


# Exact integer fixed-point multiplicative Taylor stepping, credited in part to
# chelindos-eng #370239. Generalized to signed arbitrary Gaussian maps incl p=0.
SH=128
ONE=1<<SH
MASK=ONE-1
def to_fp(x):
    def endpoint(t,up):
        s,m,e,bc=t;check(bc>=0)
        v0=(-1 if s else 1)*m
        z=e+SH
        if z>=0:return v0<<z
        k=-z
        return (v0+((1<<k)-1 if up else 0))>>k
    return endpoint(x._mpi_[0],False),endpoint(x._mpi_[1],True)
def fp_mul(a,b):
    al,ah=a;bl,bh=b
    z=[al*bl,al*bh,ah*bl,ah*bh]
    return min(z)>>SH,(max(z)+MASK)>>SH
def from_fp(z):
    return I([v(Q(z[0],ONE)).a,v(Q(z[1],ONE)).b])
def table_jet(f,J=8,octaves=10):
    rates=list(f)
    # immutable derivative coefficient intervals, signed products exact rounded
    rows=[]
    for p in rates:
        check(p>=0)
        c=f[p];u=-v(p);r=[]
        for j in range(J+1):
            r.append(to_fp(c));c=c*u/(j+1)
        rows.append(r)
    def jet(vals):
        low=[0]*(J+1);high=[0]*(J+1)
        for row,val in zip(rows,vals):
            for j,a in enumerate(row):
                x,y=fp_mul(a,val)
                low[j]+=x;high[j]+=y
        return [from_fp((a,b))for a,b in zip(low,high)]
    left=Q(0)
    for k in range(octaves):
        width=Q(2)**(k-4)
        # Exact interval anchors each octave; all 8 repeated step products enclose.
        eleft=[to_fp(exp(-v(p*left)))for p in rates]
        ew=[to_fp(exp(-v(p*width)))for p in rates]
        eh=[to_fp(exp(-v(p*width/2)))for p in rates]
        for _ in range(8):
            right=left+width;mid=(left+right)/2
            er=[fp_mul(a,b)for a,b in zip(eleft,ew)]
            em=[fp_mul(a,b)for a,b in zip(eleft,eh)]
            eb=[(r[0],l[1])for l,r in zip(eleft,er)]
            yield (v(left),v(right),v(mid),jet(em),jet(eb))
            left=right;eleft=er
def jet_exp(z):
    e=[exp(z[0])]
    for j in range(1,len(z)):
        e.append(sum(i*z[i]*e[j-i]for i in range(1,j+1))/j)
    return e
def moment_weight(a,b,c,j,root):
    return sum(comb(j,i)*(-c)**(j-i)*
               (2*(b**(i+1)*sqrt(b)-a**(i+1)*sqrt(a))/(2*i+3)
                if root else (b**(i+1)-a**(i+1))/(i+1))
             for i in range(j+1))

def signed_entropy_integral(t,R,delta,a,xm):
    """Integral of |K_{sqrt(moment)}|² (1-exp(-t)), via a positive momentum approximation.
    R≥target≥0 and ||R-target||_2 ≤ delta sqrt(∫_k exp(-a k²)).
    """
    ker=mul(kernel(R),kernel(R))
    maxabs=sum(abs(c)for c in t.values())
    gmax=exp(maxabs)-1
    rn=density(mul(R,R))
    error=gmax*delta*sqrt(1/p32(4*pi*v(a)))*(sqrt(rn)+sqrt(xm))
    J=8
    def ing(z,k):
        e=jet_exp(z);e[0]-=1
        return [-sum(k[i]*e[j-i]for i in range(j+1))for j in range(J+1)]
    total=I(0)
    for a0,b0 in zip(table_jet(scale(-1,t),octaves=11),table_jet(ker,octaves=11)):
        a,left,mid,zc,zb=a0
        a1,b1,c1,kc,kb=b0
        center=ing(zc,kc);box=ing(zb,kb)
        total+=2*pi*sum((box if j==J else center)[j]*moment_weight(a,left,mid,j,True)for j in range(J+1))
    tail=2*pi*gmax*sum(abs(c)*exp(-v(p)*left)*(sqrt(left)/v(p)+1/(2*sqrt(left)*v(p)**2))for p,c in ker.items())
    return total-tail-error

def entropy_gain(nx,ny,X,h,hp,lam):
    """Araki-Lieb-Thirring derivative deficit. See README."""
    def conv(f,g):
        z = {}
        for p,u in f.items():
            for q,w in g.items():
                rate = p*q/(p+q)
                z[rate] = z.get(rate,0)+u*w*p32(pi/v(p+q))
        return z
    # b(x) <= 1-sqrt(1-h(x)), with increasing remainder.
    b = add(*(scale(I(comb(2*j,j))/((2*j-1)*4**j),hp[j]) for j in range(1,9)))
    # R(k) >= sqrt(X(k)) >= 0 by truncation after order 20.
    a,c = sorted(X)
    R = {a/2:sqrt(X[a])}
    for j in range(1,31):
        R[a/2+j*(c-a)] = -sqrt(X[a])*comb(2*j,j)*(-X[c]/X[a])**j/((2*j-1)*4**j)
    y = -X[c]/X[a]
    delta = sum(R.values()) - sqrt(X[a]) * sqrt(1-y)
    check(delta>0)
    Rlo = add(R,{a/2:-delta})
    R2 = mul(kernel(R),kernel(R))
    Rlo2 = mul(kernel(Rlo),kernel(Rlo))
    corr = scale(ny,conv(b,b))
    A = shift(h)
    B = {(w,u):z for (u,w),z in A.items()}
    gamma=(1/(1-lam)**2-1-2*lam)/lam**2
    check(gamma>0)
    # phi(A)-phi(H) <= .5 Tr D²+Tr H D²+gamma/2 Tr H²D²+gamma/12 Tr D⁴
    # Wplus-Wminus encodes the exact translated trace polynomial.
    wplus=add(scale(I(1)/4,chain(A,B)),scale(I(1)/4,chain(A,A,B)),
              scale(gamma/24,chain(A,A,A,B)),scale(5*gamma/96,chain(A,B,A,B)))
    wminus=scale(gamma/48,chain(A,A,B,B))
    shortfall=add(wplus,scale(-1,wminus))
    # Additional quadratic correction from J-H.
    f = add(*(scale(I(comb(2*j,j))/((2*j-1)*4**j),hp[j]) for j in range(1,5)))
    k = conv(mul(KY,KY),h)
    p2 = conv(k,mul(f,f))
    p3 = conv(mul(k,f),f)
    constant = sum(p2.values())
    M = sum(corr.values())+constant
    check(0 < M < 1)
    neg = add(corr,p3,wminus)
    pos = add(wplus,scale(I(1)/2,p2))
    def pairing(w,k2):
        return sum(c*integrate({q+p:x for q,x in k2.items()}) for p,c in w.items())
    # t(r) = t_const + P(r) - N(r); d(r) >= t(r).
    t=add({Q(0):sum(corr.values())-sum(shortfall.values())+constant/2},pos,scale(-1,neg))
    maxabs=sum(abs(c)for c in t.values())
    gmax=exp(maxabs)-1
    # Uniform momentum difference 0 <= R-sqrt(X) <= delta*exp(-a |k|²/2);
    # norm difference bound independent of signs in physical-space Gaussian expansion.
    rn=density(mul(R,R))
    delta2=delta*sqrt(1/p32(4*pi*v(a)))
    error=gmax*delta2*(sqrt(rn)+sqrt(nx))
    ker=R2
    print('direct entropy t terms and kernel terms',len(t),len(ker),'Parseval error',T*error/n,flush=True)
    # Direct outward Taylor integration in u=|r|² including the signed t(r).
    J=8
    def ing(z,k):
        e=jet_exp(z);e[0]-=1
        return [-sum(k[i]*e[j-i]for i in range(j+1))for j in range(J+1)]
    total=I(0)
    for a0,b0 in zip(table_jet(scale(-1,t),octaves=11),table_jet(ker,octaves=11)):
        a,left,mid,zc,zb=a0
        a1,b1,c1,kc,kb=b0
        center=ing(zc,kc);box=ing(zb,kb)
        total+=2*pi*sum((box if j==J else center)[j]*moment_weight(a,left,mid,j,True)for j in range(J+1))
    tail=2*pi*gmax*sum(abs(c)*exp(-v(p)*left)*(sqrt(left)/v(p)+1/(2*sqrt(left)*v(p)**2)) for p,c in ker.items())
    z=total-tail-error
    print('direct entropy integral lower',z,'tail penalty',T*tail/n,flush=True)
    check(0<z<nx)
    return -T*nx*log(1-z/nx)

def higher_gain(m, xm, epm):
    """ALT at m/2 and a two-centre comparison for P**m."""
    check(3 <= m <= 10)
    A = shift(H(m))
    B = {(w,u):z for (u,w),z in A.items()}
    lm = min(normH[m],m*lam)
    check(lm < 1)
    W = scale(1/(4*(1-lm)**2),chain(A,B))
    j0 = m//2
    Xj = X
    for _ in range(1,j0):
        Xj = mul(Xj,X)
    if m%2 == 0:
        f = H(j0)
        upper = lower = Xj
    else:
        # Lower sqrt(1-u) polynomial on [0,h0], positive and decreasing.
        # Coefficients of b_j decrease, omitted tail ≤ c_6*u^6/(1-h0).
        coeff=[I(1)]+[-I(comb(2*k,k))/((2*k-1)*4**k)for k in range(1,6)]
        coeff.append(-I(comb(12,6))/(11*4**6*(1-h0)))
        check(sum(c*h0**k for k,c in enumerate(coeff))>0)
        f={}
        for j in range(j0):
            z=I(m)*comb(j0-1,j)*(-1)**j/2
            for k,c in enumerate(coeff):
                f=add(f,scale(z*c/(j+k+1),hp[j+k+1]))
        a,c = sorted(X)
        y = -X[c]/X[a]
        R = {a/2:sqrt(X[a])}
        for j in range(1,31):
            R[a/2+j*(c-a)] = -sqrt(X[a])*comb(2*j,j)*y**j/((2*j-1)*4**j)
        delta = sum(R.values()) - sqrt(X[a])*sqrt(1-y)
        check(delta>0)
        upper = mul(Xj,R)
        lower = mul(Xj,add(R,{a/2:-delta}))
    C = {}
    for p,u in f.items():
        for q,w in f.items():
            t = p*q/(p+q)
            C[t] = C.get(t,0)+ny*u*w*p32(pi/v(p+q))
    def pairing(g,R):
        k = kernel(R)
        return integrate(mul(g,mul(k,k)))
    c0=sum(C.values());check(c0>0)
    if m<=6:
        sg=add({Q(0):c0-sum(W.values())},W,scale(-1,C))
        if m%2==0:
            er=I(0);a=min(X)
        else:er=delta*maximum(X)**j0
        z=signed_entropy_integral(sg,upper,er,a,xm)
    else:
        raw=xm*(c0-sum(W.values()))+pairing(W,lower)-pairing(C,upper)
        z=(1-exp(-c0))/c0*raw
    if not z>0:return I(0)
    check(z<xm)
    return T*U**m*epm*z/(m*(m-1))


def pair_integral(psi):
    J=8
    pmin=min(psi)
    cabs=sum(abs(z)for z in psi.values())
    check(pmin>0)
    def ing(z,k):
        e=jet_exp(z);e[0]-=1
        d=[sum(k[i]*e[j-i]for i in range(j+1))for j in range(J+1)]
        return [nx**2*e[j]-d[j]for j in range(J+1)],d
    total=I(0)
    print('pair exponent terms',len(psi),flush=True)
    for a0,b0 in zip(table_jet(psi),table_jet(KX2)):
        a,b,c,zc,zb=a0
        a1,b1,c1,kc,kb=b0
        center,box=ing(zc,kc),ing(zb,kb)
        for i,factor in enumerate((pi,pi*T)):
            total+=factor*sum((box if j==J else center)[i][j]*moment_weight(a,b,c,j,bool(i))for j in range(J+1))
    r=v(pmin)
    check(cabs*exp(-r*b)<I('.5'))
    tail=2*cabs*pi*nx**2/r*exp(-r*b)*(1+T*(b+1/r))
    return total+tail

def fourth_psi(A,B,C):
    # Exact signed fourth trace difference (credited prior #348678 and #370239).
    fields=[A,B,C];group={}
    for inds in product(range(3),repeat=4):
        if len(set(inds))==1 and inds[0] in [0,1]:continue
        rev=inds[::-1]
        cycs=[tuple(v[(i+j)%4]for i in range(4))for v in (inds,rev)for j in range(4)]
        cycs += [tuple(1-i if i in [0,1] else i for i in row)for row in cycs[:]]
        key=min(cycs)
        group[key]=group.get(key,0)-(-1)**inds.count(2)
    s={}
    for inds,c in sorted(group.items()):
        if c:s=add(s,scale(I(c)/4,chain(*(fields[i]for i in inds))))
    return s


Y = {Q('2.2487192')/2:I('1.0978495'), Q('3.6568861')/2:I('-0.5646996')}
X = {Q('2.2887572')/2:I('1'), Q('4.5828509')/2:I('-0.6337586')}
h = {Q('0.1125299'):I('0.3373678'), Q('0.6564283'):I('0.2964706')}
ny = density(Y)
nx = n-ny
check(nx > 0)
X = scale(nx/density(X), X)
KY, KX = kernel(Y), kernel(X)
KX2 = mul(KX,KX)
h0 = sum(h.values())
check(h0 < 1 and all(d > 0 and p > 0 for p,d in h.items()))
fy = maximum(Y)
check(fy < 1)
hp = [{Q(0):I(1)}]
for j in range(27):
    hp.append(mul(hp[-1],h))


def H(m):
    return add(*(scale((-1)**(j+1)*comb(m,j),hp[j]) for j in range(1,m+1)))


t1 = ny*integrate(h)
def trtail(x,j):
    check(0<x<1)
    return (-log(1-x)-sum(x**i/i for i in range(1,j)))/x**j
ts=[I(0),t1]
for j in range(2,7):
    ts.append(trace(*([h]*j)))
    print('h trace',j,ts[j],flush=True)
t2,t3,t4,t5,t6=ts[2:]
lam=t6**(I(1)/6)
check(0<lam<1 and t5>0)
base=sum(ts[j]/j for j in range(1,6))
ell=base+t6*trtail(lam,6)
U=exp(ell)
L=exp(base+t6*trtail(t6/t5,6))
r = U*maximum(X)
check(r < I('.95'))
A = shift(h)
d2,d3 = tilted(h)
d4 = chain(A,A,A,ends=True)
d5 = chain(A,A,A,A,ends=True)
low = add({Q(0):ny},d2,d3,d4,d5)
surplus = add(d2,d3,d4,scale(1/(1-lam),d5))
high = add({Q(0):ny},surplus)
ep, normH = {}, {}
for m in range(2,11):
    f = H(m)
    q1, q2 = ny*integrate(f), trace(f,f)
    check(q1 > 0 and q2 > 0)
    z = q1+q2/2
    if m <= 3:
        q3 = trace(f,f,f)
        if m == 2:
            q4=trace(f,f,f,f)
            lam2=q4**(I(1)/4)
            check(0<lam2<1)
    else:
        q3 = q2**2/q1
    check(q3 > 0)
    if m==2:
        z+=q3/3+q4*trtail(q4/q3,4)
        normH[m]=lam2
    else:
        z+=q3*trtail(q3/q2,3)
        normH[m]=q3**(I(1)/3) if m<=3 else sqrt(q2)
    ep[m]=exp(-z)
    print('H moment',m,'norm',normH[m],'P bound',ep[m],flush=True)
# H_m increases in m: retain q2,q3 from m=10, but evaluate new q1 exactly.
q1_10=q1;ep10=ep[10]
for m in range(11,28):
    q1=ny*integrate(H(m))
    ep[m]=ep10*exp(q1_10-q1)
print("inverse normalization",U,flush=True)

entropy_correction = entropy_gain(nx,ny,X,h,hp,lam)
print("entropy saving per particle",entropy_correction/n,flush=True)
V = ideal(Y)+ideal(X)-entropy_correction
my, mx = moments(Y,27), moments(X,105)
V += T*(sum(my[m]/(m*(m-1)) for m in range(2,28))+my[2]*fy**26/27)
V += T*(sum(mx[m]*U**m*ep[min(m,27)]/(m*(m-1)) for m in range(3,106))
        +mx[105]*U**105*ep[27]/105)
for m in range(3,7):
    extra = higher_gain(m,mx[m],ep[m])
    print("entropy saving m =",m,"per particle",extra/n,flush=True)
    V -= extra
V += T*integrate(KX2)/2
ent = ell-integrate(mul(h,low))
ent += sum(integrate(mul(hp[j],low))/(j*(j-1)) for j in range(2,27))+integrate(mul(hp[27],low))/26
V += T*nx*ent
V += nx*(integrate(mul(add(hp[0],scale(-1,h)),surplus),-1)-ny*integrate(h,-1))

dh = {p:-2*v(p)*a for p,a in h.items()}
dh2 = mul(dh,dh)
F1 = sum(integrate(mul(mul(dh2,hp[j]),high),2) for j in range(26))
F1 += integrate(mul(mul(dh2,hp[26]),high),2)/(1-h0)
F2 = trace(dh,dh,gradient=True)+2*trace(dh,dh,h,gradient=True)
for i,j in [(0,2),(1,1),(0,3),(1,2),(1,3),(2,2)]:
    val=trace(*([dh]+[h]*j+[dh]+[h]*i),gradient=j+1)
    check(val>0)
    F2+=val*(2 if i!=j else 1)
V += nx*(2*F1-F2)/8
e2,e3 = tilted(H(2))
A2=shift(H(2))
e4=chain(A2,A2,A2,ends=True)
upper2=add({Q(0):ny},e2,e3,scale(1/(1-lam2),e4))
kappa = (sum(mx[m]*U**m for m in range(2,106))+mx[2]*U**2*r**104/(1-r))/4
V += kappa*ep[2]*integrate(mul(dh2,upper2),2)/2
gain = saving(L,lam)
print("kinetic saving per particle",gain/n,flush=True)
V -= gain
B = {(w,u):z for (u,w),z in A.items()}
C = {(u,w):a*b for u,a in h.items() for w,b in h.items()}
ov = {}
for (u,w),z in C.items():
    p = u*w/(u+w)
    ov[p] = ov.get(p,0)+ny*z*p32(pi/v(u+w))
t = I('0.04')
u = 6*t**2
w = 8*t**3
psi = add(ov, scale(w-1,chain(A,B)),scale(2-w,chain(A,C)),scale(-I(1)/2,chain(C,C)),
          scale(-2-2*u,chain(A,A,B)),scale(2+u,chain(A,A,C)),
          scale(2+2*u,chain(A,B,C)),scale(-2-u,chain(A,C,C)),scale(I(1)/3,chain(C,C,C)),fourth_psi(A,B,C),scale(lam/(1-lam),chain(A,A,A,C)))
V += pair_integral(psi)
print("bound per particle",V/n)
z = I('0.978')
series = sum((-1)**(j+1)*z**j/(j**2*sqrt(j)) for j in range(1,202))
lo = T*log(z) - 2*T/n*p32(T/(2*pi))*series - I('0.45')
check(lo > I('-0.980662'))
claim = '-0.6955687'
check(V/n < I(claim))
print(json.dumps({"interval":["-0.980662",claim]}))
