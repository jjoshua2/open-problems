# SPDX-License-Identifier: Apache-2.0
"""Exchange-calibrated angular and charge diagnostics on the actual four shells."""
from itertools import combinations, permutations, product
import sys
import time
import resource
import numpy as np
from base21 import Parent,OUT,N,L,bank,q,sha,read,eq,compact,Path
from bridge21 import rows,describe

SHELLS=[17,20,25,26]
FIELDS=['S1','S17','S20','S25','S26','S25axial','S25oblique','D2','D6','D6perp']
NN=[k+'_'+v for k in ['a','b','change'] for v in FIELDS]
W=np.array([(i,j) for i in range(6) for j in range(-5,6)
            if (i>0 or j>0) and i*i+j*j in [1]+SHELLS])
H=(W*W).sum(1)
HIGH=H>1
AXIS=(W==0).any(1)
MASKS=[H==s for s in [1]+SHELLS]+[(H==25)&AXIS,(H==25)&~AXIS]
K=W[HIGH]
assert np.array_equal([m.sum() for m in MASKS],[2,4,4,6,4,2,4])
WEIGHT=np.array([.25/(H==s).sum() for s in H[HIGH]])
Z=(K[:,0]+1j*K[:,1])/np.sqrt(H[HIGH])
BASIS=np.stack([Z**2,Z**-2],axis=1)
ROOT=np.sqrt(WEIGHT)
BETA=np.linalg.lstsq(ROOT[:,None]*BASIS,ROOT*Z**6,rcond=None)[0]
ORTH=Z**6-BASIS@BETA
NORM=np.linalg.norm(ROOT*ORTH)
assert NORM>.05
eq(BASIS.conj().T@(WEIGHT*ORTH),0.)
COEF=WEIGHT[None,:]*np.stack([Z**2,Z**6,ORTH/NORM])
DEN=N*(N-1)*(N-2)*(N-3)

def factorial(filled,waves):
    """Fourier transform of the ordered factorial density of a Slater gas."""
    filled=set(tuple(row) for row in filled)
    total=0
    for perm in permutations(range(len(waves))):
        visited=set()
        term=1
        for i in perm:
            if i in visited:
                continue
            loop=[]
            while i not in visited:
                loop.append(waves[i])
                visited.add(i)
                i=perm[i]
            shifts=np.cumsum(loop,axis=0)
            if shifts[-1].any():
                term=0
                break
            choices=filled.copy()
            for g in shifts[:-1]:
                choices.intersection_update(tuple(x-y for x,y in zip(t,g)) for t in filled)
            term*=(-1)**(len(loop)-1)*len(choices)
            if not term:
                break
        total+=term
    return total

def exact():
    occ=np.array([v for v in product(range(-2,3),repeat=2) if np.dot(v,v)<=5])
    assert len(occ)==N
    power=np.array([1+factorial(occ,[v,-v])/N for v in W])
    # Mean of a product of two cosines. Reversing the indices of
    # either ordered pair makes all four exponential terms equal.
    M=np.array([[factorial(occ,[a,-a,b,-b]) for b in K] for a in K])
    assert np.array_equal(M,M.T)
    val=np.einsum('ha,ab,hb->h',COEF,M,COEF.conj())
    eq(val.imag,0.)
    return np.r_[[power[m].mean() for m in MASKS],val.real/DEN],M

def ring():
    """Independent small finite Slater determinant quadrature, no Monte Carlo."""
    size=13
    occ=np.arange(-1,3)[:,None]
    x=2*np.pi/size*np.array(list(combinations(range(size),4)))
    A=np.exp(1j*x[:,:,None]*occ[:,0])/np.sqrt(size)
    wt=abs(np.linalg.det(A))**2
    eq(wt.sum(),1.)
    out=[]
    for z in [[0],[1,-1],[1,1,-2],[1,-1,2,-2],[1,-1,1,-1],[3,-3,1,-1],[1,1,1,-2]]:
        f=np.exp(1j*(x[:,list(permutations(range(4),len(z)))]@np.array(z))).sum(1)
        val=wt@f
        target=factorial(occ,np.array(z)[:,None])
        assert abs(val-target)<2.e-12
        out.append(dict(q=z,target=target,error=abs(val-target)))
    return out

def observe(x,check=False):
    z=np.exp((2j*np.pi/L)*(x@W.T))
    power=abs(z.sum(1))**2/N
    s=np.stack([power[:,m].mean(1) for m in MASKS],1)
    z=z[:,:,HIGH]
    i,j=np.triu_indices(N,1)
    B=(z[:,i]*z[:,j].conj()).real@COEF.T
    # Unordered edges. Subtract all incident edge pairs, restore two
    # orientations of the common edge. Convert back to ordered pairs.
    u=np.zeros((len(x),N,3),dtype=np.complex128)
    for k in range(N):
        u[:,k]=B[:,(i==k)|(j==k)].sum(1)
    total=B.sum(1)
    D=4*(abs(total)**2-(abs(u)**2).sum(1)+(abs(B)**2).sum(1))/DEN
    if check:
        sel=np.array(list(permutations(range(N),4)))
        for h in range(3):
            b=np.zeros((N,N),dtype=np.complex128)
            b[i,j]=b[j,i]=B[0,:,h]
            d=(b[sel[:,0],sel[:,1]]*b[sel[:,2],sel[:,3]].conj()).mean()
            assert abs(d-D[0,h])<1.e-14
    return np.c_[s,D],2*total/(N*(N-1))

def controls():
    free,M=exact()
    tiny=ring()
    x=bank('pilot0')[0][:,1]
    a,b=observe(x,True)
    y=np.stack([-x[:,:,1],x[:,:,0]],axis=-1)
    c,d=observe(y)
    eq(a,c,1.e-12)
    eq(b,-d,1.e-12)
    errs={}
    for name in ['refit','star']:
        s=Parent(name)
        e=s.log(x)
        r=s.log(y)
        errs[name]=abs(e[:,0]-r[:,0]).max()
        assert errs[name]<1.e-7
    print('free',free,'projection',BETA,NORM,'C4 errors',errs,flush=True)
    compact(OUT/'orderCheck.json',dict(free=free,names=FIELDS,matrix=M,labels=K,
           residualNorm=NORM,projection=BETA.real,imag=abs(BETA.imag).max(),
           logError=errs,ring=tiny,explicitFour=True,code=sha(Path(__file__))))

def samples(card,j):
    x,y,d=bank(card['sources'][j])
    assert d['bank']==card['banks'][j] and d['cfg']['ids']==card['ids'][j]
    own=Parent(d['cfg']['phase'])
    other=Parent('star' if j==0 else 'refit')
    assert own.ids==card['ids'][j] and other.ids==card['ids'][1-j]
    t=y[:,:,[5,6,4,1,2]].copy()
    t[:,:,2]*=N
    v=np.zeros_like(t)
    obs=[]
    for pts in np.array_split(x.reshape(-1,N,2),len(x)*x.shape[1]//256):
        zz=other.ev(pts)
        obs.append(np.c_[zz[:,:2],q(zz),observe(pts)[0]])
    m=np.vstack(obs).reshape(*t.shape[:2],-1)
    v[:,:,:3]=m[:,:,:3]
    z=rows(*((v,t) if j else (t,v)),card['guide'],card['shift'])[:,:,:4]
    np.testing.assert_allclose(z.sum(1),np.asarray(card['chainSums'][j])[:,:4],rtol=1.e-9,atol=1.e-7)
    return np.concatenate([z,z[:,:,2:3]*m[:,:,3:],z[:,:,3:4]*m[:,:,3:]],axis=2)

def estimate(a,b):
    w=a[...,1]/b[...,0]
    c=a+w[...,None]*b
    u,v=np.split(c[...,4:],2,axis=-1)
    p,r=u/c[...,2:3],v/c[...,3:4]
    return np.concatenate([p,r,r-p],axis=-1)

def run(i):
    t=time.monotonic()
    c=read(OUT/f'longControl{i}angle.json')
    assert c['sources']==[f'refitdraw{i}',f'stardraw{i}']
    z=describe(samples(c,0),samples(c,1),estimate,NN)
    eq(z['ratio'],c['ratio'],1.e-9)
    z.pop('chainSums')
    z.update(parent=c['sources'],banks=c['banks'],seconds=time.monotonic()-t,
             peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUT/f'order{i}.json',z)
    return z

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='test':
        controls()
    else:
        assert read(OUT/'orderCheck.json')['code']==sha(Path(__file__))
        for i in map(int,sys.argv[1:]):
            z=run(i)
            print(i,[(k,z['stats']['change_'+k]['value']) for k in FIELDS])
