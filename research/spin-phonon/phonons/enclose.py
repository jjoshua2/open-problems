"""Enclose the integrated harmonic coefficient. Pure Python integers and rationals."""
from math import isqrt, factorial
from fractions import Fraction as Q
import sys

assert __debug__
S = 1 << 56
K = int(sys.argv[1]) if len(sys.argv)>1 else 512
assert K in (128,256,512,1024)
R = 2*K//5

def down(x):
    return (x*S).__floor__()

def up(x):
    return -down(-x)

def sqrtlo(x):
    return Q(isqrt((x*S*S).__floor__()),S)

def sqrthi(x):
    return sqrtlo(x)+Q(1,S)

def fourth(x):
    return isqrt(isqrt((x*S**4).__floor__()))

def atan(q):
    s = sum(Q((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(24))
    return s,s+Q(1,49*q**49)

a,b=atan(5)
c,d=atan(239)
pl=Q(down(16*a-4*d),S)
ph=Q(up(16*b-4*c),S)
assert 0<ph-pl<=Q(2,S)
# Root table, angle in [0,pi). Drop beyond degree 40.
assert ph**41/factorial(41)<Q(1,S)
roots=[]
for i in range(K//2):
    x=2*i*pl/K
    t=Q(1)
    re=im=0
    for j in range(41):
        if j%2==0:re+=t
        else:im+=t
        t*=x/(j+1)*(-1 if j%2 else 1)
    roots.append((down(re),down(im)))

def fft(z):
    n=len(z)
    if n==1:return z
    u=fft(z[::2])
    v=fft(z[1::2])
    for j,((x,y),(a,b)) in enumerate(zip(u,v)):
        c,d=roots[j*(K//n)]
        r=(a*c-b*d)//S
        s=(a*d+b*c)//S
        z[j]=(x+r,y+s)
        z[j+n//2]=(x-r,y-s)
    return z

def transform(x):
    return [r for row in zip(*(fft(row) for row in x))
            for r,s in fft(list(row))]  # transposed order is common to all entries

mat=[[[ (0,0) for _ in range(K)] for _ in range(K)] for _ in range(3)]
t=moment=count=0
assert 3*(K//2)**2>4*R*R
for i in range(-K//2+1,K//2):
    for j in range(-K//2+1,K//2):
        m=i*i+i*j+j*j
        if not 0<m<=R*R:continue
        # a=(4/3)^.25, radial r^-3, then sqrt(3) r^-3
        u=isqrt(isqrt((27*S**4)//(64*m**6)))
        v=isqrt(isqrt((243*S**4)//(64*m**6)))
        t+=u
        moment+=((u+1)**2*(i*i+j*j))
        count+=1
        x,y=2*i+j,j
        mat[0][i][j]=((3*x*x-4*m)*u//(4*m),0)
        mat[1][i][j]=(3*x*y*v//(4*m),0)
        mat[2][i][j]=((9*y*y-4*m)*u//(4*m),0)

rl=Q(R*fourth(Q(4,3)),S)
rh=rl+Q(R,S)
# Each tail point owns area one within distance 1. Radial integrals for p=3,6.
def tail(p):
    def integral(x,s):
        return x**(2-p)/(p-2)+s*x**(1-p)/(p-1)
    return 2*pl*integral(rh+2,-1),2*ph*integral(rl-2,1)
low,high=tail(3)
tl=Q(t,S)+low
th=Q(t+count,S)+high
assert 8<tl<th<9
diag=down((tl+th)/4)
dc=max(abs(Q(diag,S)-x/2) for x in (tl,th))
# complex root error <= 6/S, roundoff <= 2/S, exact partial sums bounded by 18
ef=Q(3,S)
for _ in range(2*(K.bit_length()-1)):
    ef=(2+Q(6,S))*ef+Q(110,S)
assert ef<Q(1,10**8)
# RMS Frobenius over torus vs piecewise constant integer transform matrix.
osc=5*Q(moment,S*S)*ph**2/(3*K*K)
base=sqrthi(osc)+sqrthi(5*tail(6)[1])+sqrthi(2)*dc+2*ef
print("grid",K,"radius",R,"terms",count,"T",float(tl),float(th),"RMS",float(base),flush=True)
xx,xy,yy=map(transform,mat)
del mat

floor=S//100
inv=err=trace=0
for x,z,y in zip(xx,xy,yy):
    # Eigenvalues of diag*I - [[x,z],[z,y]], in fixed point.
    r=isqrt((x-y)**2+4*z*z)
    for sign in [-1,1]:
        v=(2*diag-x-y+sign*r)//2
        w=max(floor,v)
        trace+=isqrt(S*w)
        inv+=S*S//w+1
        err+=(w-v+2)**2
rms=base+sqrthi(Q(err,S*S*K*K))
cost=rms*sqrthi(Q(inv,S*K*K))
bl=Q(trace,S*K*K)-cost
bh=Q(trace+2*K*K,S*K*K)+cost
lower=bl/(2*Q(fourth(ph**3)+1,S))
upper=bh/(2*Q(fourth(pl**3),S))
assert 0<lower<upper<1
print("clipped trace",trace,"inverse sum",inv,"squared correction",err)
print("coefficient interval in 1e-9 Ha/e",lower*10**9//1,-(-upper*10**9//1))
