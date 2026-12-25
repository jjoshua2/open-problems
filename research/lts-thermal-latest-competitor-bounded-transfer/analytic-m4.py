"""Thermal homogeneous electron gas, rs=2. See README for the variational argument.
Builds on detochenko's Theorem B, #351723, Apache-2.0. New interval implementation
with Fourier, entropy and trace corrections, by @moussan with Codex.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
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


def weight(p, m):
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
                rhs[1 if gradient is True else gradient] = Q(1)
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



def trace_identical(f,m):
    # Every simultaneous cyclic rotation of (field at vertex i, edge i->i+1)
    # leaves determinant and coefficient unchanged. Count full orbit, not assume m.
    out=I(0)
    choices=list(product(sorted(f),sorted(KY)))
    for word in product(choices,repeat=m):
        orb={word[k:]+word[:k] for k in range(m)}
        if word!=min(orb):continue
        M=[[Q(0)]*m for _ in range(m)];a=I(len(orb))
        for j,(p,q) in enumerate(word):
            a*=f[p]*KY[q]
            M[j][j]+=p+q; k=(j+1)%m
            M[k][k]+=q; M[j][k]-=q; M[k][j]-=q
        det=Q(1)
        for k in range(m):
            pivot=M[k][k];check(pivot>0);det*=pivot
            for i in range(k+1,m):
                z=M[i][k]/pivot
                for j in range(k+1,m):M[i][j]-=z*M[k][j]
        out+=a*p32(pi**m/v(det))
    return out


def mixed_trace4(D):
    # Exact fourth trace minus both pure-center traces. Group all simultaneous
    # rotations and center exchange; each orbit has exact cardinality.
    m=4;out={};choices=list(product(sorted(D),sorted(KY)))
    for word in product(choices,repeat=m):
        fields=[x[0] for x in word]
        if all(u==0 for u,w in fields) or all(w==0 for u,w in fields):continue
        swapped=tuple(((w,u),q) for (u,w),q in word)
        orb={z[k:]+z[:k] for z in (word,swapped) for k in range(m)}
        if word!=min(orb):continue
        a=I(len(orb));M=[[Q(0)]*m for _ in range(m)];rhs=[Q(0)]*m;c=Q(0)
        for i,((u,w),p) in enumerate(word):
            a*=D[u,w]*KY[p];M[i][i]+=u+w+p;rhs[i]+=w;c+=w
            j=(i+1)%m;M[j][j]+=p;M[i][j]-=p;M[j][i]-=p
        det=Q(1)
        for k in range(m):
            pivot=M[k][k];check(pivot>0);det*=pivot;c-=rhs[k]**2/pivot
            for i in range(k+1,m):
                z=M[i][k]/pivot
                for j in range(k+1,m):M[i][j]-=z*M[k][j]
                rhs[i]-=z*rhs[k]
        check(c>0)
        out[c]=out.get(c,0)+a*p32(pi**m/v(det))
    return out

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
    mid = scale(1/ny,add(d2,scale((2-lam)/(2*(1-lam)),d3)))
    spread = scale(lam/(2*(1-lam)*ny),d3)
    mean = avg(scale(1/ny,add(d2,d3,d4)))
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
    b = add(*(scale(I(comb(2*j,j))/((2*j-1)*4**j),hp[j]) for j in range(1,6)))
    # R(k) >= sqrt(X(k)) >= 0 by truncation after order 20.
    a,c = sorted(X)
    R = {a/2:sqrt(X[a])}
    for j in range(1,21):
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
    rho = (1/(1-lam)**2-1)/(2*lam)
    shortfall = scale(I(1)/4, add(chain(A,B),scale(rho,chain(A,A,B))))
    # Additional quadratic correction from J-H.
    f = add(scale(I(1)/2,h),scale(I(1)/8,hp[2]))
    k = conv(mul(KY,KY),h)
    p2 = conv(k,mul(f,f))
    p3 = conv(mul(k,f),f)
    constant = sum(p2.values())
    M = sum(corr.values())+constant
    check(0 < M < 1)
    neg = add(corr,p3)
    pos = add(shortfall,scale(I(1)/2,p2))
    def pairing(w,k2):
        return sum(c*integrate({q+p:x for q,x in k2.items()}) for p,c in w.items())
    raw = nx*(sum(corr.values())-sum(shortfall.values())+constant/2)
    raw += pairing(pos,Rlo2)-pairing(neg,R2)
    z = (1-exp(-M))/M*raw
    check(0<z<nx)
    return -T*nx*log(1-z/nx)


def higher_gain(m, xm, epm):
    """ALT at m/2 and a two-centre comparison for P**m."""
    check(3 <= m <= 6)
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
        # Integral of the chord lower bound on the derivative.
        l = 1/(1+sqrt(1-h0))
        f = {}
        for j in range(j0):
            t = I(m)*comb(j0-1,j)*(-1)**j/2
            f = add(f,scale(t/(j+1),hp[j+1]),scale(-t*l/(j+2),hp[j+2]))
        a,c = sorted(X)
        y = -X[c]/X[a]
        R = {a/2:sqrt(X[a])}
        for j in range(1,13):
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
    c0 = sum(C.values())
    check(c0>0)
    raw = xm*(c0-sum(W.values()))+pairing(W,lower)-pairing(C,upper)
    z = (1-exp(-c0))/c0*raw
    check(0<z<xm)
    return T*U**m*epm*z/(m*(m-1))


def pair_integral(psi):
    """Evaluate both g-1 terms together using Taylor enclosures in t=r^2."""
    J = 8
    check(min(psi) > Q(1,25))
    check(sum(abs(z) for z in psi.values()) < 1)
    # jets store derivatives divided by factorial
    def jet(f2, t):
        z = [I(0)]*(J+1)
        for p,c in f2.items():
            u = -v(p)
            a = c*exp(u*t)
            z[0] += a
            for i in range(1,J+1):
                a = a*u/i
                z[i] += a
        return z

    def both(t):
        z = jet(psi,t)
        e = [exp(z[0])]
        for j in range(1,J+1):
            e.append(sum(i*z[i]*e[j-i] for i in range(1,j+1))/j)
        e[0] -= 1
        k = jet(KX2,t)
        d = [sum(k[i]*e[j-i] for i in range(j+1)) for j in range(J+1)]
        return [nx**2*e[j]-d[j] for j in range(J+1)], d

    def power_int(a,b,c,j,root):
        val = I(0)
        for i in range(j+1):
            def anti(t):
                if root:
                    return 2*t**(i+1)*sqrt(t)/(2*i+3)
                return t**(i+1)/(i+1)
            val += comb(j,i)*(-c)**(j-i)*(anti(b)-anti(a))
        return val

    val = I(0)
    a = I(0)
    for k in range(10):
        width = I(2)**(k-4)
        for _ in range(8):
            b = a+width
            c = (a+b)/2
            center, box = both(c), both(I([a.a,b.b]))
            for i, factor in enumerate([pi, pi*T]):
                for j in range(J+1):
                    f2 = (box if j==J else center)[i][j]
                    val += factor*f2*power_int(a,b,c,j,i)
            a = b
    # t >= 511.5, |exp(psi)-1| <= 3 exp(-t/25), KX² <= nx².
    tail = 3*pi*nx**2*25*exp(-a/25)*(1+T*(a+25))
    return val+tail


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
t2, t3, t4 = (trace(*([h]*j)) for j in (2,3,4))
for j,t in [(2,t2),(3,t3),(4,t4)]:
    z=trace_identical(h,j);check(z.a<=t.b and t.a<=z.b)
t5,t6=(trace_identical(h,j) for j in (5,6))
check(t5>0 and t6>0)
lam = min(sqrt(sqrt(t4)),t6**(I(1)/6))
check(0 < lam < 1)
print("higher determinant trace powers",t4,t5,t6,"lambda",lam,flush=True)
ell = t1+t2/2+t3/3+t4/4+t5/5+t6/(6*(1-lam))
U = exp(ell)
L = exp(t1+t2/2+t3/3+t4/4+t5/5+t6/6)
r = U*maximum(X)
check(r < I('.95'))
A = shift(h)
d2,d3 = tilted(h)
d4 = chain(A,A,A,ends=True)
low = add({Q(0):ny},d2,d3,d4)
surplus = add(d2,d3,scale(1/(1-lam),d4))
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
            lam2 = q3**(I(1)/3)
            check(0 < lam2 < 1)
    else:
        q3 = q2**2/q1
    check(q3 > 0)
    z += sum(q3*(q3/q2)**(j-3)/j for j in range(3,13))
    normH[m] = q3**(I(1)/3) if m<=3 else sqrt(q2)
    ep[m] = exp(-z)
print("inverse normalization",U,flush=True)

entropy_correction = entropy_gain(nx,ny,X,h,hp,lam)
print("entropy saving per particle",entropy_correction/n,flush=True)
V = ideal(Y)+ideal(X)-entropy_correction
my, mx = moments(Y,27), moments(X,105)
V += T*(sum(my[m]/(m*(m-1)) for m in range(2,28))+my[2]*fy**26/27)
V += T*(sum(mx[m]*U**m*ep[min(m,10)]/(m*(m-1)) for m in range(3,106))
        +mx[105]*U**105*ep[10]/105)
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
upper2 = add({Q(0):ny},e2,scale(1/(1-lam2),e3))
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
u = 3*t+6*t**2
w = 3*t**2+8*t**3
psi = add(ov, scale(w-1,chain(A,B)),scale(2-w,chain(A,C)),scale(-I(1)/2,chain(C,C)),
          scale(-2-2*u,chain(A,A,B)),scale(2+lam/(1-lam)+u,chain(A,A,C)),
          scale(2+2*u,chain(A,B,C)),scale(-2-u,chain(A,C,C)),scale(I(1)/3,chain(C,C,C)))
V += pair_integral(psi)
u4=3*t;w4=3*t**2
D=add(A,B,scale(-1,C))
mixed4=mixed_trace4(D)
# δ = previous relaxed log-g bound minus exact-fourth + sharper tail.
# Previous combined tangent splits into order4 and order5 tangents.
# Remove relaxed m4 λ term and previous m>=5 λ^2 term, add exact m4,
# stronger m>=5 trace tail via actual B^3 C, retain m5 tangent.
delta=add(scale(lam/(1-lam)+u4,chain(A,A,C)),scale(-lam/(1-lam),chain(A,A,A,C)),
          scale(-2*u4,chain(A,A,B)),scale(2*u4,chain(A,B,C)),scale(-u4,chain(A,C,C)),
          scale(w4,chain(A,B)),scale(-w4,chain(A,C)),scale(I(1)/4,mixed4))
# δ≥0: exact m4 improves superadditivity plus tangent, higher tail sharper.
newpsi=add(psi,scale(-1,delta))
neg=sum(abs(c) for c in newpsi.values())
I0=sum(a/v(p) for p,a in delta.items())*nx**2
I1=mul(KX2,delta)
cost=pi*exp(-neg)*(I0-sum(a/v(p) for p,a in I1.items())+T*sqrt(pi)/2*sum(a/p32(v(p)) for p,a in I1.items()))
check(cost>0)
print("exact m4 analytic correction per particle",cost/n,"coeff abs sum",neg,flush=True)
V-=cost
print("bound per particle",V/n)
z = I('0.978')
series = sum((-1)**(j+1)*z**j/(j**2*sqrt(j)) for j in range(1,202))
lo = T*log(z) - 2*T/n*p32(T/(2*pi))*series - I('0.45')
check(lo > I('-0.980662'))
claim = '-0.6954857'
check(V/n < I(claim))
print(json.dumps({"interval":["-0.980662",claim]}))
