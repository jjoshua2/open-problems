"""Prove a lower bound on the ground-state energy per site of a spin-1/2 triangular magnet, and check which QMBL cells it
covers.   OPENBLAS_NUM_THREADS=4 python prove.py hexagon19_J2_0.json      (about 5 GB; see README.md for the argument)"""
import json, sys
from cluster import *
def cell(n):
    """Periods of QMBL's periodic triangular cells, as in qrec_verify.hamiltonians.triangular_cluster."""
    L=round(n**.5)
    if L*L==n: return (L,0),(0,L)
    m=round((n/3)**.5); assert 3*m*m==n; return (m,m),(-m,2*m)
def index(n):
    (a,b),(c,d)=cell(n); det=a*d-b*c; assert det==n; reps={}
    def key(x,y):  # reduce modulo the two periods, exactly
        u=(x*d-y*c)//det; w=(a*y-b*x)//det; return x-u*a-w*c,y-u*b-w*d
    pts=sorted({key(x,y) for x in range(-2,3*max(map(abs,(a,b,c,d)))) for y in range(-2,3*max(map(abs,(a,b,c,d))))}); assert len(pts)==n
    ix={p:i for i,p in enumerate(pts)}; return pts,lambda x,y: ix[key(x,y)]
def fits(P,n):
    _,ix=index(n); return all(len({ix(*f(p)) for p in P})==len(P) for f in point_group())
def check(P,terms,D,n,J2=0):
    pts,ix=index(n); T=np.array([[ix(x+a,y+b) for a,b in pts] for x in range(-12,13) for y in range(-12,13)]); at=lambda p: T[(p[0]+12)*25+p[1]+12]
    keys=[];ws=[]
    for f in point_group():
        Q=[at(f(p)) for p in P]; A=np.sort(np.array(Q),0); assert (np.diff(A,axis=0)>0).all(), 'cluster does not fit'
        for w,op in terms:
            c=[]
            for i,j in op: lo,hi=np.minimum(Q[i],Q[j]),np.maximum(Q[i],Q[j]); c.append(lo.astype(np.int64)*n+hi)
            k=c[0] if len(c)==1 else np.minimum(c[0],c[1])*n*n*1+np.maximum(c[0],c[1])+n**4*4
            keys.append(k);ws.append(np.full(n,w,np.int64))
    u,inv=np.unique(np.concatenate(keys),return_inverse=True); s=np.zeros(len(u),np.int64); np.add.at(s,inv,np.concatenate(ws))
    want={}
    for J,V in ((D,((1,0),(0,1),(1,-1))),(J2,((1,1),(2,-1),(1,-2)))):
        for x,y in V:
            for a,b in zip(T[12*25+12],at((x,y))): k=int(min(a,b))*n+int(max(a,b)); want[k]=want.get(k,0)+12*J
    got={int(a):int(b) for a,b in zip(u,s) if b}; return got=={k:v for k,v in want.items() if v}
if __name__=='__main__':
    c=json.load(open(sys.argv[1])); P=[tuple(p) for p in c['sites']]; D=c['D']; J2=Fraction(c['J2']); mu=Fraction(c['bound'])
    G=symmetries(P); terms=[(w,op) for w,*rep in c['weights'] for op in {tuple(sorted(tuple(sorted((g[a],g[b]))) for a,b in rep)) for g in G}]
    target={(1,0):1}
    if J2: target[(1,1)]=J2
    assert covers(P,terms,D,target); print('weights average to the Hamiltonian of the infinite lattice')
    good=[n for n in (36,48,64,100,108,144,196,300,324,400,576,900,1764) if fits(P,n) and check(P,terms,D,n,int(J2*D))]
    print('and to that of the periodic cells with',good,'sites',flush=True)
    if '--cells-only' not in sys.argv: assert certify(P,terms,D,mu); print('PROVED: energy per site >=',mu,'=',float(mu))
