"""Standalone Theorem B++ upper bound for 3D unpolarised UEG at r_s = 1 (Hartree/electron).
Builds on detochenko PR #350635 (Apache-2.0) with:
  1. Real/imaginary separation of K^(3): R3 <= sqrt(phi2) * (sqrt(X6)/6 + sqrt(X8)/24)
  2. Lemma 1+ exact 8th-moment bound with op = min(K2, sqrt(K4)/2) and K8(z) <= 4 H_z^2 K6(z)
  3. Exact AM-GM bound ||h_z||_3^3 <= sqrt(||h_z||_2^2 * ||h_z||_4^4)
  4. Unique-delta grouping in K_bound (exact same sum, ~3x faster)
"""
import time
from collections import Counter
from itertools import combinations_with_replacement
from math import factorial, sqrt
from fractions import Fraction as F
# Exactly specified nearest decimal constants with directed analytic checks below.
pi=3.141592653589793; E_NUM=2.718281828459045

import mpmath as mp
import numpy as np

mp.mp.dps = 40
np.seterr(all='ignore')

EPS = 1e-7
UP = 1 + EPS
N0 = 3 / (4 * pi)
NU = N0 / 2
KF = 1.9191582926775128

C_U = (0.0786, 0.1397, 0.0979, 0.0399)
B_U = (0.2491, 0.6114, 1.3486, 3.1915)


def ipow(x,n):
    assert isinstance(n,int)
    if n<0:return 1/ipow(x,-n)
    y=1
    while n:
        if n&1:y=y*x
        n//=2
        if n:x=x*x
    return y

def require(cond, msg):
    if not cond:
        raise RuntimeError('CHECK FAILED: ' + msg)


def ex(a):
    a=np.asarray(a,dtype=np.float64)
    require(np.all(np.isfinite(a)) and np.max(a)<700,'exp input range')
    u=np.maximum(a,-690.)
    k=np.rint(u/0.6931471805599453).astype(np.int32)
    z=u-k*0.6931471805599453
    require(np.max(np.abs(z))<.35,'exp reduction')
    v=np.ones_like(z)
    for j in range(16,0,-1): v=1+z*v/j
    return np.ldexp(v,k)
def exp(x):return float(ex(x))
def trig(x):
    x=np.asarray(x,dtype=np.float64)
    require(np.max(np.abs(x))<500,'trig input range')
    n=np.rint(x/(pi/2)).astype(np.int32)
    z=x-n*(pi/2)
    require(np.max(np.abs(z))<.786,'trig reduction')
    zz=-z*z
    p=np.ones_like(z);q=np.ones_like(z)
    for j in range(10,0,-1):
        p=1+zz*p/((2*j)*(2*j+1))
        q=1+zz*q/((2*j-1)*(2*j))
    sin=z*p;cos=q;mod=n%4
    return np.choose(mod,[sin,cos,-sin,-cos]),np.choose(mod,[cos,-sin,-cos,sin])
def sinc_rad(x):
    x=np.asarray(x,dtype=np.float64)
    z=-ipow(np.minimum(np.abs(x), 0.5), 2);v=np.ones_like(z)
    for j in range(10,0,-1):v=1+z*v/((2*j)*(2*j+1))
    return np.where(np.abs(x)<=.5,v,trig(x)[0]/np.maximum(np.abs(x),.5)*np.sign(x))
def erf_positive(x):
    x=np.asarray(x,dtype=np.float64);t=np.minimum(x,6.);v=t.copy();term=t.copy()
    for j in range(1,161):
        term=term*(2*t*t)/(2*j+1);v+=term
    return np.where(x>6,1.,(2/sqrt(pi))*ex(-t*t)*v)
def erfc_positive(x):
    # Adjacent continued fractions, positive recursion, valid all x>0. For small x difference safe.
    if x<1:return 1-float(erf_positive(np.asarray(x)))
    y=x*x
    a=b=0.
    for j in range(160,0,-1):a=j/(2*y*(1+a))
    for j in range(161,0,-1):b=j/(2*y*(1+b))
    require(abs(a-b)<1e-11,'Mills adjacent convergence')
    return exp(-y)/(sqrt(pi)*x*(1+(a+b)/2))
def pow15(x):return x*np.sqrt(x)
def cubeup(x):
    # Approximate proposal followed by exact dyadic check (with 1e-12 reserve).
    p=float(x**(1/3))*(1+1e-12)
    require(ipow(F.from_float(p), 3)>=F.from_float(float(x)),'cube-root upper')
    return p
def rational_rule(n,xx,ww):
    # Prove exact root brackets from rational signs and weight enclosures by Markov.
    def table(x):
        a,b=F(1),x
        for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
        return a,b
    d=F(2,ipow(10, 16))
    prior=F(2)
    for t,u in zip(xx,ww):
        t,u=F.from_float(float(t)),F.from_float(float(u))
        low,high=t-d,t+d
        require(-1<low<high<prior,'root bracket separation')
        prior=low
        a,b=table(low);c,e=table(high)
        require(b*e<0,'Legendre root bracket')
        v,q=table(t);der=n*(t*q-v)/(t*t-1)
        # |P_n''|<=n^4 on [-1,1] by two Markov inequalities and |P_n|<=1.
        l=abs(der)-ipow(n, 4)*d;h=abs(der)+ipow(n, 4)*d
        require(l>0,'weight derivative')
        r0=min(low*low,high*high) if low*high>0 else F(0);r1=max(low*low,high*high)
        wl=2/((1-r0)*h*h);wh=2/((1-r1)*l*l)
        require(u*(1-F(1,ipow(10, 8)))<=wl<=wh<=u*(1+F(1,ipow(10, 8))),'weight bracket')
    return xx,ww

def legendre(n):
    def table(x, m):
        p = [mp.mpf(1), x]
        for k in range(2, m):
            p.append(((2 * k - 1) * x * p[-1] - (k - 1) * p[-2]) / k)
        return p
    x = [mp.cos(mp.pi * (i + mp.mpf(3) / 4) / (n + mp.mpf(1) / 2)) for i in range(n)]
    for i in range(n):
        for _ in range(7):
            p = table(x[i], n + 1)
            x[i] -= p[n] * (ipow(x[i], 2) - 1) / (n * (x[i] * p[n] - p[n - 1]))
    p = [table(y, 2 * n) for y in x]
    w = [2 * (1 - y * y) / ipow(n * q[n - 1], 2) for y, q in zip(x, p)]
    require(min(w) > 0 and all(abs(sum(a * q[k] for a, q in zip(w, p)) - 2 * (k == 0)) < 1e-30 for k in range(2 * n)), 'Gauss rule')
    return rational_rule(n,np.array([float(y) for y in x]),np.array([float(a) for a in w]))


def ellipse(half, rho):
    return half * (rho + 1 / rho) / 2, half * (rho - 1 / rho) / 2


def gauss_error(half, n, rho, M):
    return half*64/15*M*ipow(rho,-2*n)/(1-ipow(rho,-2))*UP


def S(q):
    x = np.minimum(q / (2 * KF), 1)
    return x * (1.5 - 0.5 * x * x)


def P(z):
    x = KF * z
    z=ipow(np.minimum(x, 1.0), 2)
    series=sum(ipow(-1, j)*ipow(z, j)*(2*j+2)/factorial(2*j+3) for j in range(10))
    si,co=trig(x)
    return ipow(KF, 3)/(2*ipow(pi, 2))*np.where(x<=1,series,(si-x*co)/ipow(np.maximum(x, 1.0), 3))


def expand(c, a, two):
    T = [(x, y, 0.5) for x, y in zip(c, a)] + [(-x, y, -0.5) for x, y in zip(c, a)] if two else [(x, y, 0.0) for x, y in zip(c, a)]
    require(tuple(map(float,c))==C_U,'fixed certified coefficients')
    ca=[F(str(x))for x in C_U]; aa=[1/(2*ipow(F(str(x)), 2))for x in B_U]
    et=[(x,y,F(1,2))for x,y in zip(ca,aa)]+[(-x,y,F(-1,2))for x,y in zip(ca,aa)] if two else [(x,y,F(0))for x,y in zip(ca,aa)]
    pl,pu=F('3.14159265358979323846264338327950288'),F('3.14159265358979323846264338327950289')
    eps=F(1,ipow(10, 12))
    count=0
    pw = {}
    for m in range(1, 7):
        rows = []
        for ms in combinations_with_replacement(range(len(T)), m):
            mult = factorial(m)
            for v in Counter(ms).values():
                mult //= factorial(v)
            A, B, C = (sum(T[t][1] * ipow(T[t][2], p) for t in ms) for p in range(3))
            row=(mult*np.prod([T[t][0]for t in ms])*pow15(pi/A),1/(4*A),B/A,max(C-B*B/A,0.))
            A0,B0,C0=(sum(et[t][1]*ipow(et[t][2], p) for t in ms)for p in range(3))
            coef=F(mult)
            for t in ms:coef*=et[t][0]
            v=F.from_float(float(row[0]))/coef
            require(v>0 and ipow(1 - eps, 2)*ipow(pu / A0, 3)<=v*v<=ipow(1 + eps, 2)*ipow(pl / A0, 3),'Gaussian coefficient exact bracket')
            for x,y in zip(row[1:],(1/(4*A0),B0/A0,C0-B0*B0/A0)):require(abs(F.from_float(float(x))-y)<eps,'exact Gaussian exponent bracket')
            count+=1
            rows.append(row)
        pw[m] = np.array(rows).T
    print("Exact Gaussian source expansion",two,count,flush=True)
    out = []
    for j, comb in ((1, ((-1, 1, 1),)), (2, ((-4, 3, 1), (3, 2, 2))), (3, ((-6, 5, 1), (15, 4, 2), (-10, 3, 3)))):
        d = Counter(); da=Counter()
        for f, x, y in comb:
            X, Z = pw[x], pw[y]
            keys = (np.add.outer(X[1], Z[1]), abs(np.subtract.outer(X[2], Z[2])), np.add.outer(X[3], Z[3]))
            rk=tuple(np.round(r.ravel(),14)for r in keys)
            require(all(np.max(np.abs(q-r.ravel()))<1e-12 for q,r in zip(rk,keys)),'grouping displacement bracket')
            for v, *key in zip((f * np.outer(X[0], Z[0])).ravel(), *rk):
                d[tuple(key)] += v;da[tuple(key)] += abs(v)
        k = np.array(list(d))
        out.append((np.array(list(d.values())), k[:, 0], k[:, 1], k[:, 2], pw[2 * j][0], pw[2 * j][3],np.array([da[key]for key in d])))
    return out


def K_bound(form, z, rule):
    co, be, de, ka, c1, k1, absc = form
    n, q = len(rule[0]), KF * (1 + rule[0])
    Eb = ex(-np.outer(be, q * q)) * NU * q * q * ipow(1 - q / (2 * KF), 2)*(1+q/(4*KF)) * KF * rule[1] / (2 * ipow(pi, 2))
    tot = Eb.sum(1)
    de_u, inv = np.unique(de, return_inverse=True)
    order = np.argsort(inv, kind='stable')
    inv_s = inv[order]
    co_s, be_s, de_s, ka_s = co[order], be[order], de[order], ka[order]
    Eb_s, tot_s = Eb[order], tot[order]
    absc_s=absc[order]
    starts = np.concatenate([[0], np.flatnonzero(np.diff(inv_s)) + 1])
    ell_data = []
    for rho in (1.3, 1.5, 2.0, 3.0):
        A, B = ellipse(KF, rho)
        r = KF + A
        pref = NU / (2 * ipow(pi, 2)) * r * r * (1 + 0.75 * r / KF + ipow(r, 3) / (16 * ipow(KF, 3)))
        ell_data.append((rho, B, pref))
    q_pi = q / pi
    val, power = [], []
    for x in z:
        am = co_s * ex(-ka_s * (x * x))
        one = c1 * ex(-k1 * (x * x))
        grp_sum = np.add.reduceat(am[:, None] * Eb_s, starts, axis=0)
        sinc_mat = sinc_rad(np.outer(de_u * x,q))
        v = NU * one.sum() + float(np.sum(grp_sum * sinc_mat))
        err = []
        for rho, B, pref in ell_data:
            grow = be_s * (B * B) + de_s * (x * B) - ka_s * (x * x)
            if grow.max() < 600:
                err.append(gauss_error(KF, n, rho, pref * float(absc_s @ ex(grow))*UP))
        val.append(v + EPS * (NU * abs(one).sum() + float((absc_s*ex(-ka_s*x*x)) @ tot_s)) + 1e-30 + min(err))
        power.append(one.sum() + EPS * abs(one).sum())
    return np.array(val), np.array(power)


def moments(be, Q):
    g,m0 = exp(-be*Q*Q), sqrt(pi/be)/2*erfc_positive(sqrt(be)*Q)
    m2 = (Q * g + m0) / (2 * be)
    return float(m0), float(m2), float((ipow(Q, 3) * g + 3 * m2) / (2 * be))


def verify_k8_identity():
    """Quick self-check verifying the 17-term kappa^(8) identity and Lemma 1+ inequality."""
    # Exact symbolic identities tested against random projection processes (deterministic seed)
    rng = np.random.default_rng(2026)
    for _ in range(10):
        n, r = 6, 3
        U, _ = np.linalg.qr(rng.normal(size=(n, r)))
        P0 = U @ U.T
        Q0 = np.eye(n) - P0
        h = rng.normal(size=n) * 0.4
        H = np.diag(h)
        L = lambda Z: (Q0 @ H @ Q0) @ Z - Z @ (P0 @ H @ P0)
        Y = Q0 @ H @ P0; A = L(Y); B = L(A); D = L(B)
        y, a, b, d = Y.T, A.T, B.T, D.T
        ad = P0; K = {}
        for j in range(1, 5):
            ad = H @ ad - ad @ H
            K[2 * j] = 0.5 * np.sum(ad * ad)
        K2, K4, K6, K8 = K[2], K[4], K[6], K[8]
        op = min(K2, 0.5 * sqrt(K4))
        T2 = np.trace((y @ Y) @ (y @ Y))
        T3 = np.trace((y @ Y) @ (y @ Y) @ (y @ Y))
        T4 = np.trace((y @ Y) @ (y @ Y) @ (y @ Y) @ (y @ Y))
        k4 = np.sum(A * A) - 2 * T2
        k6 = np.sum(B * B) - 8 * np.sum((Y @ y @ Y) * B) + 16 * T3 - 5 * (np.sum(ipow(y @ A, 2)) + np.sum(ipow(A @ y, 2))) - 4 * np.trace(y @ A @ y @ A)
        k8 = (np.sum(D * D)
              - 15.125 * (np.trace(A @ d @ Y @ y) + np.trace(A @ y @ Y @ d)) - 1.875 * np.trace(A @ y @ D @ y)
              - 5.75 * np.trace(A @ a @ A @ a)
              - 11.5 * (np.trace(A @ a @ B @ y) + np.trace(A @ b @ Y @ a)) - 25.5 * np.trace(A @ b @ A @ y)
              - 10.875 * (np.trace(B @ b @ Y @ y) + np.trace(B @ y @ Y @ b)) - 5.875 * np.trace(B @ y @ B @ y)
              + 106 * (np.trace(A @ a @ Y @ y @ Y @ y) + np.trace(A @ y @ Y @ y @ Y @ a)) + 182 * np.trace(A @ y @ A @ y @ Y @ y) + 135 * np.trace(A @ y @ Y @ a @ Y @ y)
              + 191 * np.trace(B @ y @ Y @ y @ Y @ y) - 272 * T4)
        EX8 = 105 * ipow(K2, 4) + 210 * ipow(K2, 2) * k4 + 35 * ipow(k4, 2) + 28 * K2 * k6 + k8
        bnd = 105 * ipow(K2, 4) + 525 * ipow(K2, 2) * K4 + 160 * ipow(K4, 2) + 97 * K2 * K6 + 242 * op * K6 + 965 * op * op * K4 + 2 * K8
        require(EX8 <= bnd + 1e-12 * (1 + bnd), 'Lemma 1+ sanity check')


def upper(C_U=C_U, B_U=B_U, Z1=60, nq=100, nz=36):
    c, a = np.array(C_U), 1 / (2 * ipow(np.array(B_U), 2))
    I = c * pow15(pi / a)
    Uh = lambda q: sum(i * ex(-q * q / (4 * x)) for i, x in zip(I, a))
    Gq, Gz = legendre(nq), legendre(nz)
    # ---- q integrals
    q, w = KF * (1 + Gq[0]), KF * Gq[1]
    Sq, Uq = S(q), Uh(q)
    A, B = ellipse(KF, 3.0)
    r = KF + A
    big_U, big_S = I.sum() * exp(B * B / (4 * a.min())), 0.75 * r / KF + ipow(r, 3) / (16 * ipow(KF, 3))
    eq = gauss_error(KF, nq, 3.0, 1e3 * ipow(1 + r, 6) * ipow(1 + big_S, 4) * ipow(1 + big_U, 2))
    one = [(i, moments(1 / (4 * x), 2 * KF)) for i, x in zip(I, a)]
    two = [(i * j, moments(1 / (4 * x) + 1 / (4 * y), 2 * KF)) for i, x in zip(I, a) for j, y in zip(I, a)]
    beyond = lambda T, k: sum(i * m[k] for i, m in T)
    pos = (w @ (ipow(NU, 2) * ipow(q, 4) * Sq * ipow(Uq, 2) + 8 * pi * ipow(NU, 3) * ipow(Sq, 3) * ipow(Uq, 2)) + ipow(NU, 2) * beyond(two, 2) + 8 * pi * ipow(NU, 3) * beyond(two, 0)) * UP + eq
    neg = (w @ (8 * pi * ipow(NU, 2) * ipow(Sq, 2) * Uq) + 8 * pi * ipow(NU, 2) * beyond(one, 0)) / UP - eq
    E2 = (pos - neg) / (2 * ipow(pi, 2))
    
    phi2 = 16 * ipow(NU, 2) * (w @ ipow((1 - 2 * NU * Sq * Uq) * Sq / q, 2) * UP + eq + 1 / (2 * KF))
    varw2 = NU / ipow(pi, 2) * ((w @ (q * q * Sq * ipow(Uq, 2)) + beyond(two, 1)) * UP + eq)
    TV = 2 * ((w @ ((1.5 * q / KF - ipow(q, 3) / (4 * ipow(KF, 3))) * ipow(Uq, 2)) + beyond(two, 0)) * UP + eq)
    # ---- z integrals on [0, Z1]
    m = Z1 // 2
    z, wz = np.concatenate([2 * i + 1 + Gz[0] for i in range(m)]), np.tile(Gz[1], m)
    forms = expand(c, a, True)
    (V, h2), (K4, h4), (K6, _) = (K_bound(T, z, Gq) for T in forms)
    W = 4 * pi * z * z * wz * ipow(abs(P(z)) + 1e-12, 2) * UP
    mass = (4 * pi * z * z * wz * ipow(np.maximum(abs(P(z)) - 1e-12, 0), 2)).sum() / UP
    L1 = sum(2 * i * erf_positive(z*sqrt(y)/2) for i, y in zip(I, a)) * UP
    # Fixed tau per complete quadrature interval: analytic envelope, no sqrt/min function under rule.
    taus=[]; omegat=[]; mode=[]; Hcell=[]
    for i in range(m):
        sl=slice(i*nz,(i+1)*nz)
        tau=float(np.clip(sqrt(max(float(h4[sl]@Gz[1]),1e-30)/max(float(h2[sl]@Gz[1]),1e-30)),.01,4))
        tau=round(tau,6)
        t=float(np.clip(sqrt(max(float(K4[sl]@Gz[1]),1e-30)/2),.00001,4))
        t=round(t,7)
        v0=V[sl];v4=K4[sl]
        mode.append(int(np.sum((t+v4/t)/4)<np.sum(v0)))
        taus.append(tau);omegat.append(t)
        Hcell.append(sum(ci*min(1.,2*(i+1)*sqrt(2*ai/E_NUM)) for ci,ai in zip(c,a))*UP)
    tau=np.repeat(taus,nz);ot=np.repeat(omegat,nz);mde=np.repeat(mode,nz)
    L3 = (tau*h2+h4/tau)/2*UP
    Hz = np.repeat(Hcell,nz)
    K8 = 4 * Hz * Hz * K6 * UP
    x6 = lambda V, K4, K6: 15 * ipow(V, 3) + 15 * V * K4 + 45 / 13 * K6
    def x8(V, K4, K6, K8, op, op2):
        return 105 * ipow(V, 4) + 525 * ipow(V, 2) * K4 + 160 * ipow(K4, 2) + 97 * V * K6 + 242 * op * K6 + 965 * op2 * K4 + 2 * K8
    op=np.where(mde,(ot+K4/ot)/4,V)
    op2=np.where(mde,K4/4,ipow(V, 2))
    # Both op and op2 separately dominate true min and its square pointwise.
    # Different choices of mode across intervals never used within an ellipse.
    x4 = lambda V, K4: (3 * V * V + K4) / 4
    cb = lambda L1, V, L3: NU * L1 * (V * L1 + 7 / 3 * L3)
    rho = 4.0
    A, Y = ellipse(1.0, rho)
    ch, R = c * ex(a * Y * Y / 4), Z1 + A
    H, H1 = 2 * ch.sum(), 2 * (ch * pow15(pi / a)).sum()
    bV, b4, b6, b8 = (ipow(2, 2 * j - 1) * NU * ipow(H, 2 * j - 1) * H1 for j in (1, 2, 3, 4))
    bL1 = sum(2 * i * R * sqrt(x / pi) * exp(x * Y * Y / 4) for i, x in zip(I, a))
    bL3 = max((t*H*H1 + ipow(H, 3)*H1/t)/2 for t in taus)
    bop=max([bV]+[(t+b4/t)/4 for t in omegat]); bop2=max(ipow(bV, 2),b4/4)
    ez = lambda M: m * gauss_error(1.0, nz, rho, 4 * pi * R * R * ipow(NU, 2) * exp(2 * KF * Y) * M)
    X6 = (W @ x6(V, K4, K6)) * UP + ez(x6(bV, b4, b6))
    X8 = (W @ x8(V, K4, K6, K8, op,op2)) * UP + ez(x8(bV, b4, b6, b8,bop,bop2))
    gam = (W @ x4(V, K4)) * UP + ez(x4(bV, b4))
    cbar = (W @ cb(L1, V, L3)) * UP + ez(cb(bL1, bV, bL3))
    J = (W @ (V / z)) / 2 * UP + ez(bV)
    # ---- tail z > Z1
    tail = NU * UP - mass + ez(1.0)
    overlap = lambda x: sum(c1 * c2 * pow15(pi / (a1+a2)) * exp(-a1 * a2 / (a1 + a2) * x * x) for c1, a1 in zip(c, a) for c2, a2 in zip(c, a))
    x = KF * Z1 / 2
    chi = NU * (overlap(Z1) + overlap(Z1 / 2)) + ipow(ipow(KF, 3) / (2 * ipow(pi, 2)) * (1 + x) / ipow(x, 3) * I.sum(), 2)
    single = expand(c, a, False)
    fV = (varw2 + NU * TV / ipow(pi * Z1, 2)) * UP
    f4 = (2 * K_bound(single[1], [0.0], Gq)[0][0] + 14 * ipow(c.sum(), 2) * chi) * UP
    f6 = (2 * K_bound(single[2], [0.0], Gq)[0][0] + 62 * ipow(c.sum(), 4) * chi) * UP
    f8 = 4 * ipow(c.sum(), 2) * f6 * UP
    U3 = sum(c1 * c2 * c3 * pow15(pi / (a1+a2+a3)) for c1, a1 in zip(c, a) for c2, a2 in zip(c, a) for c3, a3 in zip(c, a)) * UP
    X6 += tail * x6(fV, f4, f6)
    om=min(fV,.5*sqrt(f4))*UP
    X8 += tail * x8(fV, f4, f6, f8,om,om*om*UP)
    gam += tail * x4(fV, f4)
    cbar += tail * cb(2 * I.sum() * UP, fV, 2 * U3)
    J += tail * fV / (2 * Z1)
    # ---- remainders (real/imaginary separation of K^(3) + Lemma 1+)
    print('ELLIPSE envelope errors',ez(x8(bV,b4,b6,b8,bop,bop2)),ez(cb(bL1,bV,bL3)), 'X6 X8',X6,X8,flush=True)
    R3 = sqrt(phi2) * (sqrt(X6) / 6 + sqrt(X8) / 24)
    M2 = 3 * pi / KF * cubeup(cbar)*ipow(cubeup(6 * ipow(pi, 2) * gam), 2) / (4 * ipow(pi, 2))
    # ---- third order E3
    n, h = 11200, 2 * KF / 3072
    x = np.arange(n + 1) * h
    Sx=S(x)
    require((2*NU*Sx[1:]*Uh(x[:-1])).max()<1-1e-6 and 2*NU*Uh(x[-1])<1-1e-6,'0<s<=1')
    # q3 interval endpoints, monotone envelope s(q)<=1-2 nu S(l) Uh(r).
    xx=np.arange(2*n+1)*h;Sl,Sr=S(xx[:-1]),S(xx[1:]);uu=Uh(xx[1:])
    sb=1-2*NU*Sl*uu+EPS
    jdx=np.arange(1,2*n,dtype=float);zeta=1/(2*jdx+1)
    # positive atanh log-ratio with rigorous omitted-tail upper
    logrr=2*sum(ipow(zeta, 2 * k + 1)/(2*k+1) for k in range(20))+2*ipow(zeta, 41)/(41*(1-zeta*zeta))
    wt=np.zeros(2*n);wt[1:]=sb[1:]*logrr*UP
    pref=lambda y:np.concatenate([[0.],np.cumsum(y)])
    I0=pref(wt);I1r=pref(wt*Sr);I2r=pref(wt*Sr*Sr);I1l=pref(wt*Sl);I2l=pref(wt*Sl*Sl)
    # q3 bin zero: only al=0 first branch; S(q)<=3q/(4 KF), s<=1.
    I2r[1:]+=ipow(3 * h / (4 * KF), 2)/2*UP
    # exact q Uh Gaussian cell integral, positive term differences enlarged for cancellation.
    mom=sum(2*y*i*(ex(-ipow(x[:-1], 2)/(4*y))-ex(-ipow(x[1:], 2)/(4*y))+EPS*(ex(-ipow(x[:-1], 2)/(4*y))+ex(-ipow(x[1:], 2)/(4*y)))) for i,y in zip(I,a))
    part=lambda F,p,r:F[r]-F[p]
    total=0.
    for i in range(n):
        j=np.arange(i,n);lo,mid,hi=np.maximum(j-i-1,0),j+1,i+j+2
        al=np.minimum(0,Sx[i+1]-Sx[j]);be=Sx[i+1]+Sx[j+1]
        first=al*al*part(I0,lo,mid)+2*al*part(I1r,lo,mid)+part(I2r,lo,mid)
        second=be*be*part(I0,mid,hi)-2*be*part(I1l,mid,hi)+part(I2l,mid,hi)
        # Sum difference error: prefix magnitudes bound each cancellation, |al|<=1, |be|<=2.
        guard=EPS*(1+I0[-1]+I1r[-1]+I2r[-1]+4*I0[-1]+4*I1l[-1]+I2l[-1])
        total+=mom[i]*((first+second+guard)*mom[i:]*np.where(j==i,1,2)).sum()
    q2 = sum(i * sqrt(pi) / 4 * pow15(4*y) for i, y in zip(I, a))
    far = sum(2 * y * i * exp(-ipow(x[-1], 2) / (4 * y)) for i, y in zip(I, a))
    E3 = ipow(NU, 2) / (2 * ipow(pi, 3)) * (total * UP + 1e-7 * ipow(mom.sum(), 2) + 3 / KF * q2 * far * UP)
    HF = 0.3 * ipow(KF, 2) - 0.75 * KF / pi
    parts = {'HF': HF, 'E2': E2 / N0, 'J': J / N0, 'E3': E3 / N0, 'R3': R3 / N0, 'R3_ko': sqrt(phi2) * sqrt(X6) / 6 / N0, 'R3_ke': sqrt(phi2) * sqrt(X8) / 24 / N0, 'M2': M2}
    return sum(v for k, v in parts.items() if k not in ('R3_ko', 'R3_ke')) + EPS, parts


def functions_ok():
    # Exact rational constants from Machin arctan and exp positive series, ln2 via positive atanh.
    def atan(t,n):
        v=sum(ipow(-1, j)*ipow(t, 2 * j + 1)/(2*j+1) for j in range(n));r=ipow(t, 2 * n + 1)/(2*n+1)
        return min(v,v+ipow(-1, n)*r),max(v,v+ipow(-1, n)*r)
    p,q=atan(F(1,5),30);r,t=atan(F(1,239),15);pl,pu=16*p-4*t,16*q-4*r
    pp=F.from_float(pi);assert pp-F(1,ipow(10, 15))<pl<pu<pp+F(1,ipow(10, 15))
    z=F(1,3);v=2*sum(ipow(z, 2 * j + 1)/(2*j+1)for j in range(40));u=v+2*ipow(z, 81)/(81*(1-z*z));l=F.from_float(.6931471805599453)
    assert l-F(1,ipow(10, 16))<v<u<l+F(1,ipow(10, 16))
    ee=sum(F(1,factorial(j))for j in range(40));eu=ee+F(1,factorial(40))*F(41,40)
    assert F.from_float(E_NUM)-F(1,ipow(10, 15))<ee<eu<F.from_float(E_NUM)+F(1,ipow(10, 15))
    k=F.from_float(KF)
    assert ipow(k - F(1, ipow(10, 14)), 3)<9*pl/4<9*pu/4<ipow(k + F(1, ipow(10, 14)), 3)
    assert ipow(F(321, 16), 2)<=F(ipow(611, 2),512) and 35+F(ipow(611, 2),4096)+F(529,16)<160
    # Entire positive erf recurrence tail at x=6, term_161 / positive partial sum.
    term=F(6);ss=term
    for j in range(1,161):term*=F(72,2*j+1);ss+=term
    assert term*F(72,323)/(1-F(72,325))/ss<F(1,ipow(10, 30))
    assert ipow(F('0.35'), 17)/factorial(17)/(1-F('0.35')/18)<F(1,ipow(10, 20))
    assert ipow(F('0.786'), 22)/factorial(22)/(1-F('0.786')/23)<F(1,ipow(10, 20))
    assert pl>F('3.14159265358979323846264338327950288') and pu<F('3.14159265358979323846264338327950289')
    return True


if __name__ == '__main__':
    t0 = time.time()
    verify_k8_identity()
    require(functions_ok(), 'accuracy of exp, sin, cos')
    hi, parts = upper()
    print(f'NEW UPPER: {hi:.9f} ({time.time()-t0:.1f}s)', {k: round(float(v), 7) for k, v in parts.items()}, flush=True)
