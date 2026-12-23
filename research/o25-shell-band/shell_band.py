"""O-25: how the band covered by a fixed number of Fourier shells shrinks with N (2D HEG).

Scaled units: rs=1, area A=pi*N, q means q*rs. Square cell L=sqrt(pi N),
reciprocal spacing dq=2 sqrt(pi/N). Shells = distinct |n|^2 (square) or
a^2-a b+b^2 (triangular reciprocal lattice, same area).
"""
import json, math
from math import pi, sqrt, log

def square_shells(kmax):
    s=set()
    R=int(sqrt(kmax))+1
    for a in range(-R,R+1):
        for b in range(-R,R+1):
            m=a*a+b*b
            if 0<m<=kmax: s.add(m)
    return sorted(s)

def tri_shells(kmax):
    s=set()
    R=int(sqrt(kmax))+2
    for a in range(-R,R+1):
        for b in range(-R,R+1):
            m=a*a-a*b+b*b
            if 0<m<=kmax: s.add(m)
    return sorted(s)

# triangular: A=sqrt3/2 a^2=pi N -> b=4pi/(sqrt3 a); b^2 = 8 pi/(sqrt3 N) *? check numeric below
def dq_square(N): return 2*sqrt(pi/N)
def dq_tri(N):
    a=sqrt(2*pi*N/sqrt(3)); return 4*pi/(sqrt(3)*a)

rows=[]
for N in [26,37,42,57,58,74,90,114,128,162,256,512,1024]:
    dq=dq_square(N); m8=square_shells(50)[:8][-1]
    q8=dq*sqrt(m8)
    # shells needed to reach q=1.49 (the 74e eight-shell edge, F-030) and q=2.0
    need={}
    for qc in (1.49,2.0,2.51):
        K=(qc/dq)**2
        need[str(qc)]={"K":round(K,1),"shells":len(square_shells(K)),
                       "modes":round(pi*K),"modes_per_e":round(pi*K/N,3)}
    rows.append({"N":N,"dq":round(dq,4),"q8_square":round(q8,3),
                 "q8_over_kF_bal":round(q8/sqrt(2),3),
                 "q8_tri":round(dq_tri(N)*sqrt(tri_shells(50)[:8][-1]),3),
                 "need":need})
    print(rows[-1])

# Landau-Ramanujan check: distinct m<=K vs 0.7642 K/sqrt(ln K)
print("\nLandau check")
for K in [13,45,181,724,2896]:
    c=len(square_shells(K)); pred=0.764223653*K/sqrt(log(K))
    print(K,c,round(pred,1),round(c/pred,3))

# cost: naive density modes O(N*M), M=qcut^2 N/4 ; FFT grid points ~ (L qcut/pi)^2 = N qcut^2/pi
print("\ncost qcut=2: N, modes M, naive N*M, fft grid")
for N in [74,114,256,1024,4096]:
    M=4*N/4; print(N,int(M),int(N*M),round(N*4/pi))

# orbital grid: fixed G grid points -> q_orb,max=dq*sqrt(G/pi); fails vs kF_bal=sqrt2 when N> 4G/(pi*2)... solve dq*sqrt(G/pi)=sqrt2
print("\norbital grid fixed G: N where q_orb,max = kF_bal")
for G in [256,1024,4096]:
    # 2 sqrt(pi/N) sqrt(G/pi)=2 sqrt(G/N)=sqrt2 -> N=2G
    print(G,2*G)

json.dump(rows,open("results.json","w"),indent=1)
