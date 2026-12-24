# Second program: rebuild the cluster operator from run.py's WEIGHTS with other code; (a) add up all its images on a
# 12x12 torus and compare with the Heisenberg Hamiltonian; (b) smallest eigenvalue by Lanczos on all 2^18 states.
import ast,sys,numpy as np,itertools
from fractions import Fraction
import scipy.sparse.linalg as sla
src=open(sys.argv[1]).read(); g=lambda k,e: ast.literal_eval(src.split(k+'=',1)[1].split(e,1)[0].strip()+(']' if e=='\n]\n' else ''))
S=g('SITES','\n'); W=g('WEIGHTS','\n]\n'); n=len(S)
xy=lambda p: np.array([p[0]+.5*p[1],3**.5/2*p[1]]); inv=lambda v:(round(v[0]-v[1]/3**.5),round(2*v[1]/3**.5))
c=sum(map(xy,S))/n; R=[]
for f in(1,-1):
    for k in range(6):
        t=k*np.pi/3; R.append(np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])@np.diag([1,f]))
near=lambda q:[i for i,p in enumerate(S) if np.linalg.norm(xy(p)-q)<1e-6]
G=[m for m in ([near(r@(xy(p)-c)+c) for p in S] for r in R) if all(m)]; G=[[a[0] for a in m] for m in G]
T={}
for w,*op in W:
    for q in {frozenset(frozenset(m[i] for i in p) for p in op) for m in G}: T[q]=T.get(q,0)+w
print('cluster symmetries',len(G),'terms',len(T))
L=12; tot={}
for r in R:
    P=[inv(r@xy(p)) for p in S]
    for a in range(L):
        for b in range(L):
            Q=[((x+a)%L)*L+(y+b)%L for x,y in P]; assert len(set(Q))==n
            for q,w in T.items():
                k=frozenset(frozenset(Q[i] for i in p) for p in q); tot[k]=tot.get(k,0)+w
bonds={frozenset([frozenset([x*L+y,((x+d)%L)*L+(y+e)%L])]) for x in range(L) for y in range(L) for d,e in((1,0),(0,1),(1,-1))}
print('torus sum is the Hamiltonian:',len(bonds)==3*L*L and all(tot.get(k,0)==(12*10**6 if k in bonds else 0) for k in set(tot)|bonds))
def ss(v,p):
    i,j=sorted(p); u=v.reshape(2**i,2,2**(j-i-1),2,-1); o=.25*u; o[:,0,:,1]=-.25*u[:,0,:,1]+.5*u[:,1,:,0]; o[:,1,:,0]=-.25*u[:,1,:,0]+.5*u[:,0,:,1]; return o.reshape(-1)
def H(v):
    r=np.zeros_like(v)
    for q,w in T.items():
        x=v
        for p in q: x=ss(x,p)
        r+=w/1e6*x
    return r
if len(sys.argv)>2: 
    e=sla.eigsh(sla.LinearOperator((2**n,)*2,matvec=lambda v:H(v.reshape(-1)),dtype=float),k=1,which='SA',tol=1e-6)[0]; print('smallest eigenvalue',e)
