"""Independent check of a certificate: python3 indep.py L J2 [mutate]
Taken from the author's side as DATA only: list of operators (type, sites), scales, Z, basis W, momentum labels, lam.
Every W gives a positive form, so W needs no trust. Positivity of Z, phases, operators, algebra, moments: all redone here."""
import sys; sys.dont_write_bytecode=True
import pickle,struct,subprocess,os
from fractions import Fraction
import numpy as np
L=int(sys.argv[1]); v=sys.argv[2]; mut=sys.argv[3] if len(sys.argv)>3 else ''
tag=f"square{L}_{Fraction(v).numerator}-{Fraction(v).denominator}"
sys.path.insert(0,'../..')
import certify,relax                               # only to read off the data listed above
opts=dict(eval(sys.argv[4])) if len(sys.argv)>4 else {}
P=certify.problem('square',L,v,log=lambda *a,**k:None,**opts)
d=pickle.load(open(f'out/{tag}.pkl','rb')); Z,lam=d['Z'],d['lam']
eqs=relax.stationary(P.lat,P.lat.distances(),opts.get('odd',9),opts.get('fives',5))
data=[dict(kind=b.kind,ops=b.ops,scale=b.scale,k=list(b.k),star=b.star,W=[w.toarray() for w in b.real]) for b in P.blocks]
eq=[(eqs[i],l) for i,l in zip(P.eq_rows,lam)]; unit=P.unit; authorfloor=d['bound']; raw=certify.solve.floor(P,Z,lam)[0]
del P
# ---- own part
N=L*L; eps=np.zeros((3,3,3)); 
for a,b,c in((0,1,2),(1,2,0),(2,0,1)): eps[a,b,c]=1; eps[a,c,b]=-1
def word(c,sites,axes):
    """c * product of Paulis -> (real coef, power of i, x, z), string i^p X^x Z^z with Y = i X Z"""
    x=z=0; p=0
    for s,a in zip(sites,axes):
        if a in(0,1): x|=1<<s
        if a in(1,2): z|=1<<s
        p+=a==1
    if abs(np.imag(c))>0: p+=1; c=np.imag(c)
    return (float(np.real(c)),p%4,x,z)
def operator(t,s):
    R=range(3); o=[]
    if t==0: o=[(1j,s,(2,))]
    if t==3: o=[(1,(),())]
    if t==4: o=[(1,s,(a,a)) for a in R]
    if t==1: o=[(eps[2,a,b],s,(a,b)) for a in R for b in R]                 # (a x b)_z
    if t==2: o=[(1j,s,(2,a,a)) for a in R]
    if t==5: o=[(1j*eps[a,b,c],s,(a,b,c)) for a in R for b in R for c in R]
    if t==6: o=[(1,s,(0,1)),(1,s,(1,0))]
    if t==7: o=[(1j*eps[c,a,b],s,(a,b,e)) for c,e in((0,1),(1,0)) for a in R for b in R]
    if t==8: o=[(1j*eps[a,b,c],s,(a,b,c,e,e)) for a in R for b in R for c in R for e in R]
    if t==9: o=[(1,s,(a,a,b,b)) for a in R for b in R]
    if t==10:o=[(eps[2,a,b],s,(a,b,e,e)) for a in R for b in R for e in R]
    if t==11:o=[(1,s,(a,1-a,e,e)) for a in(0,1) for e in R]
    assert all(len(set(q))==len(q) for _,q,_ in o)
    return [word(*w) for w in o if w[0]!=0]
buf=bytearray(); I=lambda x:buf.extend(struct.pack('<i',x)); D=lambda x:buf.extend(struct.pack('<d',x))
def put(o):
    I(len(o))
    for c,p,x,z in o: D(c); I(p); buf.extend(struct.pack('<QQ',x,z))
sh=lambda s,r:tuple(((q//L+r//L)%L)*L+(q%L+r%L)%L for q in s)
j2=Fraction(v); J=[unit,int(j2*unit)]
H=[]
for q in range(N):
    for m,j in(((0,1),0),((1,0),0),((1,1),1),((1,L-1),1)):
        if J[j]: H+=[word(J[j],(q,sh((q,),m[0]*L+m[1])[0]),(a,a)) for a in range(3)]
I(L); put(H); I(len(data)); low=9; trace=0
for B in data:
    n=len(B['ops']); I(B['kind']); I(n)
    for t,s in B['ops']:
        for r in range(N): put(operator(t,sh(s,r)))
    Q=np.zeros((n,n,N))
    for kk,(k,st,W) in enumerate(zip(B['k'],B['star'],B['W'])):
        z=Z[data.index(B)][kk]; z=(z+z.T)/2; low=min(low,np.linalg.eigvalsh(z)[0])
        q=W.conj()@z@W.T; r=np.arange(N)
        ph=np.array([np.exp(2j*np.pi*(((a//L)*(k//L)+(a%L)*(k%L))%L)/L) for a in r])
        Q+=(q[:,:,None]*ph).real*st/N
    Q*=(B['scale'][:,None]*B['scale'])[:,:,None]
    if mut=='coef' and B['kind']==0: Q[1,2,3]*=1.01
    if mut=='kind' and B['kind']==1: Q*=1.001
    buf.extend(Q.astype('<f8').tobytes())
I(len(eq))
for s,l in eq: D(l); put(operator(8 if len(s)==5 else 5,s))
D(1.0); D(float(j2))
f=f'out/{tag}{mut}.bin'; open(f,'wb').write(buf)
print(tag,mut,'least eigenvalue of Z',low,'\nauthor: floor before allowance %.12f, proved %.12f'%(raw,authorfloor),flush=True)
subprocess.run(['./indep',f],check=True); os.remove(f)
