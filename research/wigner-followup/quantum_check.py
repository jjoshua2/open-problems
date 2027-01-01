"""Independent fixtures for the quantum review and FORCE.md. Python 3 + mpmath."""
from fractions import Fraction as F
from itertools import combinations
from math import cos, erfc, exp, fsum, hypot, isqrt, pi, sqrt
import mpmath as mp


def exact():
    assert __debug__
    # Integrate in y=(r/h)^2. Second moment is in units h^2, gradient in h^-2.
    poly = [3, -6, 3]
    assert sum(F(q, j + 1) for j, q in enumerate(poly)) == 1
    assert sum(F(q, j + 2) for j, q in enumerate(poly)) == F(1, 4)
    assert 12*F(1, 2) == 6
    # Let a^4=4/3. Enclose q^(-3/2) with integer arithmetic.
    scale = 10**10
    low = isqrt(isqrt(4*scale**4//3))
    al, ah = F(low, scale), F(low + 1, scale)
    assert al**4 < F(4, 3) < ah**4
    assert F(99, 100)*al > 1 and 3*ah**2*99**2 < 35000
    assert F(1732, 1000)**2 < 3
    assert F(6)/(F(1732, 1000)*al/2)**3 < 8
    lo, hi = F(0), F(0)
    for j in range(1, 25):
        shell = [i*i+i*k+k*k for i in range(-j, j+1)
                 for k in range(-j, j+1) if max(abs(i),abs(k),abs(i+k))==j]
        assert len(shell) == 6*j and 4*min(shell) >= 3*j*j
        for q in shell:
            s = isqrt(q*scale**2)
            lo += F(scale, (s+1)*q)/ah**3
            hi += F(scale, s*q)/al**3
    assert F(17, 2) < lo < hi < hi+F(8,24) < 9
    assert F(18)/(3*al)**3 < F(55,100)
    # This T enclosure and deletion imply an inverse-cube cap < 10 on the trial.
    assert 9/F(99,100)**3 < 10
    # 3.14 < pi < 22/7, by the usual alternating Machin expansion.
    def arctan(q,n):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    assert F(157,50)<16*arctan(5,6)-4*arctan(239,5)
    assert 16*arctan(5,5)-4*arctan(239,6)<F(22,7)
    assert F(177,100)**2 < F(157,50) and F(178,100)**2 > F(22,7)
    assert 12/F(177,100)+F(16,16)/F(4,5)**3 < 9
    assert 6*(4*F(999,1000)**2-2)/7 > F(1,2)
    print("exact: orbital, spacing, plateau, trial; 24-shell T in (8.5,9) incl. tail")
    tau, H = F(1,10), 36
    k = tau-2*tau*tau/(1-2*tau)**3
    assert k == F(39,640)
    assert (F(17,2)-F(55,100))/H >= F(11,50)
    assert (H-F(5,2)*9)/H == F(3,8)
    assert 4*6*F(3,8) == 3**2  # 6 z^2 - 3 z + 3/8 >= 0
    assert (F(17,2)/(43*k))**3 < H
    t = F(43,50)
    assert t*t+2*F(178,100)/(H*k) < (F(22,9)-t)**2
    assert F(11,50)/F(22,9) == F(9,100)
    print("exact: kappa=39/640, packing, clipping, divergence, F1 >= 0.09/sqrt(rs)")


def deletion(n):
    # Square torus of fixed area n even before deletion. Include the regular self.
    L, alpha = sqrt(n), 1.36
    a = (4/3)**.25
    m, k = int(L/a)+1, int(L/(sqrt(3)*a))+1
    X = [(L*(i+(j%2)*.5)/m, L*j/(2*k)) for j in range(2*k) for i in range(m)]
    M = len(X)
    assert M == 12
    def green(x,y):
        value = -2*sqrt(pi)/(alpha*n)
        for u in range(-5,6):
            for v in range(-5,6):
                r = hypot(x+L*u,y+L*v)
                value += erfc(alpha*r)/r if r else -2*alpha/sqrt(pi)
        for u in range(-10,11):
            for v in range(-10,11):
                if u or v:
                    q = hypot(u,v)/L
                    value += erfc(pi*q/alpha)*cos(2*pi*(u*x+v*y)/L)/(n*q)
        return value
    h = green(0,0)/2
    pairs = {(i,j): green(X[i][0]-X[j][0], X[i][1]-X[j][1])
             for i,j in combinations(range(M),2)}
    full = h+fsum(pairs.values())/M
    test = [h+fsum(pairs[i,j] for i,j in combinations(S,2))/n
            for S in combinations(range(M),n)]
    avg = fsum(test)/len(test)
    pred = h+(n-1)/(M-1)*(full-h)
    assert len(test)==792 and min(test)<avg<max(test)
    assert abs(pred-avg)<1e-12 and abs(avg-(n-1)/(M-1)*full)>.01
    print(f"numeric: M={M} N={n}, {len(test)} subsets, self retained, error < 1e-12")


def shear():
    # For a planar determinant-one lattice the dual is its quarter-turn.
    # At Ewald split sqrt(pi), the two off-origin contributions coincide.
    mp.mp.dps=55
    a=mp.root(mp.mpf(4)/3,4)
    def w(t):
        E=mp.exp(2*t)
        values=[]
        for i in range(-7,8):
            for j in range(-7,8):
                if i or j:
                    r=a*mp.sqrt((E*(2*i+j)**2+3*j*j/E)/4)
                    values.append(mp.erfc(mp.sqrt(mp.pi)*r)/r)
        return mp.fsum(values)-2
    t=mp.mpf('1e-7')
    left, center, right=w(-t),w(0),w(t)
    c=(left-2*center+right)/(2*t*t)
    assert abs(c+center/4)<mp.mpf('1e-13')
    assert abs((left-right)/(2*t**3)) > mp.mpf('.001')
    print("numeric: centered quadratic coefficient",mp.nstr(c,15),"and nonzero odd term")


def div_check(fn, h):
    def component(k,t):
        return fn(t if k==0 else 0, t if k==1 else 0)[0][k]
    d=fsum((component(k,-2*h)-8*component(k,-h)
            +8*component(k,h)-component(k,2*h))/(12*h) for k in (0,1))
    assert abs(d-fn(0,0)[1])<1e-8


def plateau():
    # The field depends only on displacements relative to the tagged site.
    a=(4/3)**.25
    six=[(a*cos(j*pi/3),a*cos((j-1.5)*pi/3)) for j in range(6)]
    def test(neighbors):
        def evaluate(x,y):
            bx=by=gx=gy=div=0
            Q=1
            for r,t in neighbors:
                dx,dy=x-r,y-t
                s=(dx*dx+dy*dy)/(a*a)
                d=abs(s-1)
                if d>=.075:
                    continue
                u=max(0,(d-.005)/.07)
                c=(1-u)**3*(1+3*u+6*u*u)
                cp=-30*u*u*(1-u)**2/.07*(1 if s>1 else -1)
                f=c*(s-1)
                bx+=dx*f
                by+=dy*f
                gx+=2*dx*cp/(a*a)
                gy+=2*dy*cp/(a*a)
                Q+=c
                div+=2*f+2*s*(c+(s-1)*cp)
            return (bx/Q,by/Q),(div-(gx*bx+gy*by)/Q)/Q
        div_check(evaluate,2e-6)
        return evaluate(0,0)[1]
    assert abs(test(six)-12/7)<1e-12
    assert test([(0,0)]*10)==0
    test(six+[(a*sqrt(1.035),0)]*64+[(0,0),(a*sqrt(.95),0)])
    print("numeric: shell field, regular, coincident and crowded transition derivatives < 1e-8 error")


def move():
    # Independent finite free-pair probes of the local differential and Taylor
    # inequalities. No periodic ground-state comparison is inferred here.
    H=36
    def evaluate(x,y,others):
        gx=gy=axx=ayy=axy=dx=dy=A=0
        for r,t in others:
            u,v=x-r,y-t
            l=hypot(u,v)
            A+=l**-3
            gx-=u/l**3
            gy-=v/l**3
            axx+=3*u*u/l**5-l**-3
            axy+=3*u*v/l**5
            ayy+=3*v*v/l**5-l**-3
            dx-=3*u/l**5
            dy-=3*v/l**5
        Q=max(H,A)
        if A<H:
            dx=dy=0
        L=hypot(1,hypot(gx,gy)/Q**(2/3))
        bx,by=gx/(L*Q),gy/(L*Q)
        vx,vy=bx*Q**(1/3),by*Q**(1/3)
        z=hypot(vx,vy)
        div=(A-axx*vx*vx-2*axy*vx*vy-ayy*vy*vy)/(L*Q)
        div-=(3-2*z*z)*(dx*vx+dy*vy)/(3*Q**(4/3))
        assert div>=A/Q-2.5*z*z-3*z*(A>H)-1e-10
        assert abs(div)<10
        return (bx,by),div,Q
    def energy(X):
        return fsum(1/hypot(x-r,y-t) for (x,y),(r,t) in combinations(X,2))
    count=0
    clipped=set()
    for sep in (1.17,.49,.25,.1,.002,1e-6):
        X=[(0,0),(sep,-.12*sep),(-.03,.95),(-.5,-.12),(.2,-.8),(1.2,.2)]
        Y=[]
        work=0
        for i,(x,y) in enumerate(X):
            others=X[:i]+X[i+1:]
            r=min(hypot(x-u,y-v) for u,v in others)
            def tag(dx,dy):
                return evaluate(x+dx,y+dy,others)
            div_check(tag,r*1e-4)
            (bx,by),_,Q=tag(0,0)
            clipped.add(Q==H)
            assert hypot(bx,by)<=r
            work+=Q*(bx*bx+by*by)
            Y.append((x-.1*bx,y-.1*by))
            count+=1
        assert energy(X)-energy(Y)>=39/640*work
    assert len(clipped)==2
    print(f"numeric: {count} force divergences < 1e-8 error, both branches, 6 simultaneous moves")


if __name__=='__main__':
    exact()
    for n in (5,7):
        deletion(n)
    shear()
    plateau()
    move()
