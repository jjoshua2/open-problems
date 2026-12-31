"""Hubbard model on the periodic 8x8 lattice, t = 1, U = 8, 28 + 28 electrons: rigorous upper bound on the ground-state energy per site.

The trial state is two copies of one state of a four-row strip (8x4 sites, a ring in x, 28 electrons, total spin zero), joined at
both seams by one layer of two-by-two gates. The strip state is a matrix-product state with full spin symmetry and a mirror
symmetry. It is not stored: `search` grows it from a small stored state, as the ground state of an effective strip Hamiltonian.
Nothing in the search is trusted. `Proof` and `seam_energy` evaluate the energy of whatever state the search returns, with a bound on
every rounding error. README.md has the argument."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import numpy as np, math, time, sys, json, base64, zlib
from functools import lru_cache
from fractions import Fraction
START=time.time()
def say(*a): print(f'[{time.time()-START:6.1f} s]',*a,file=sys.stderr,flush=True)
UPPER='@UPPER@'          # the claim
PLAN=@PLAN@      # sizes of the search: multiplets kept on a bond, multiplets added before each cut, sweeps
W=8; ELECTRONS=28          # ring length; electrons of a strip of four rows

# ============================================ SPINS AND OPERATORS (trusted) ============================================
# Spins are doubled throughout. The sites of a strip are ordered k = W*row + x. A bond between k-1 and k carries sectors r = (N,J), the number of electrons and
# the spin of the sites before it, and D[r] multiplets of J+1 states in each. A site is empty, has one electron, or two: s = 0, 1, 2, with spin
JS=(0,1,0)
ms=lambda j: range(-j,j+1,2)
@lru_cache(None)
def cg(a,ma,b,mb,c,mc):
    """Clebsch-Gordan coefficient <a ma, b mb | c mc>: its square is computed exactly, then rounded twice"""
    if ma+mb!=mc or not abs(a-b)<=c<=a+b or (a+b+c)%2 or abs(ma)>a or abs(mb)>b or abs(mc)>c: return 0.
    f=lambda x: math.factorial(x//2); s=Fraction(0)
    for k in range(0,a+b-c+1,2):
        d=[k,a+b-c-k,a-ma-k,b+mb-k,c-b+ma+k,c-a-mb+k]
        if min(d)>=0: s+=Fraction((-1)**(k//2),math.prod(map(f,d)))
    p=Fraction((c+1)*f(a+b-c)*f(a-b+c)*f(-a+b+c)*f(a+ma)*f(a-ma)*f(b+mb)*f(b-mb)*f(c+mc)*f(c-mc),f(a+b+c+2)); return math.copysign(math.sqrt(p*s*s),s)
def nu(a,b): return math.sqrt(math.sqrt((a+1)*(b+1)))
def tau(k,mu,a,ma,b,mb):
    """<a ma| T_mu |b mb> for the tensor operator T of rank k with sum of all squares one"""
    return cg(b,mb,k,mu,a,ma)/math.sqrt(a+1)
OPS=[(0,0,0),(1,1,0),(2,2,0),(1,1,2),(1,0,1),(2,1,1),(0,1,1),(1,2,1),(2,0,0),(0,2,0)]      # all operators of a site: (s of the bra, s of the ket, rank), elements tau
WERR=1e-13          # allowance for the error of every recoupling weight
@lru_cache(None)
def recouple(k1,s1,s2,k2,K,a1,a2,b1,b2):
    """An operator X of rank k1 has the reduced block x between bond spins a1, a2: X_mu = x nu(a1,a2) tau. This is the weight w in the reduced block
    w A[a1,b1]^T x A[a2,b2] of the product of X with the site operator (s1,s2,k2), coupled to rank K, between the next bond spins b1, b2"""
    if not (abs(k1-k2)<=K<=k1+k2 and (k1+k2+K)%2==0 and abs(a1-a2)<=k1<=a1+a2 and abs(b1-b2)<=K<=b1+b2): return 0.
    t=[]
    for M in ms(K):
        for mb2 in ms(b2):
            mb1=mb2+M; x0=tau(K,M,b1,mb1,b2,mb2)
            if x0==0: continue
            for mu1 in ms(k1):
                c0=cg(k1,mu1,k2,M-mu1,K,M)
                if c0==0: continue
                for m2 in ms(JS[s2]):
                    ma2=mb2-m2; ma1=ma2+mu1; m1=mb1-ma1
                    if abs(ma2)>a2 or abs(ma1)>a1 or abs(m1)>JS[s1]: continue
                    t.append(x0*c0*tau(k1,mu1,a1,ma1,a2,ma2)*nu(a1,a2)*tau(k2,M-mu1,JS[s1],m1,JS[s2],m2)*cg(a1,ma1,JS[s1],m1,b1,mb1)*cg(a2,ma2,JS[s2],m2,b2,mb2))
    assert math.fsum(map(abs,t))/nu(b1,b2)*40*2.0**-53<WERR/8; return math.fsum(t)/nu(b1,b2)      # each term has less than 40 roundings
def weight(t0,a,t1,s1,s2,j):
    """the same between channels t = (charge, rank); a: number in OPS, or -1 for the identity with the Jordan-Wigner sign; j = spins (a1,a2,b1,b2)"""
    if a<0: return recouple(t0[1],s1,s2,0,t0[1],*j)*math.sqrt(JS[s1]+1)*(-1)**(t0[0]*s1) if s1==s2 and t0==t1 else 0.
    o=OPS[a]; return recouple(t0[1],s1,s2,o[2],t1[1],*j) if o[0]==s1 and o[1]==s2 else 0.
# Site basis: empty, up, down, c+_up c+_down |empty>. C: creation of an electron with the Jordan-Wigner sign, D: annihilation, scaled so that
# the scalar product (C D)^0 = - sum over spin of c+_i c_j for i before j. Hopping is this plus its conjugate.
IDX={0:[(0,0)],1:[(1,1),(2,-1)],2:[(3,0)]}; PAR=np.array([0,1,1,0]); CT=(1,1)
def matrices(a):
    """components of a site operator, [component, bra, ket]"""
    s1,s2,k=OPS[a]; T=np.zeros((k+1,4,4))
    for i,m in IDX[s1]:
        for j,n in IDX[s2]:
            for z,mu in enumerate(ms(k)): T[z,i,j]=tau(k,mu,JS[s1],m,JS[s2],n)
    return T
AN=[np.array([[0,1,0,0],[0,0,0,0],[0,0,0,1],[0,0,0,0]],float),np.array([[0,0,1,0],[0,0,0,-1],[0,0,0,0],[0,0,0,0]],float)]; PJ=np.diag([1.,-1,-1,1])
C4=C5=math.sqrt(2); D6=D7=-2.
COMP={a:matrices(a) for a in range(10)}; COMP['C']=C4*COMP[4]+C5*COMP[5]; COMP['D']=D6*COMP[6]+D7*COMP[7]
def grp(A,i):
    g={}
    for q in A: g.setdefault(q[i],[]).append(q[1-i])
    return g
