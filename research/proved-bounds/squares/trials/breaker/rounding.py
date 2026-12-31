"""Attack on the error budget of proof.py: exact couplings, high-precision phases, long-double recomputation of the coefficients."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'../..')
import pickle,relax,certify,proof
from fractions import Fraction
import numpy as np, mpmath as mp
EPS=2.**-53
# phases alone, no operators needed, all L
for L in (4,6,8,10,12,14,16):
    cells=[(a,b) for a in range(L) for b in range(L)]; K=np.array(cells)/np.array((L,L))
    ph=np.exp(2j*np.pi*(np.array(cells)@K.T)); mp.mp.dps=30
    ex=[complex(mp.expjpi(mp.mpf(2*q)/L)) for q in range(L)]
    X=np.array([[ (a[0]*k[0]+a[1]*k[1])%L for k in cells] for a in cells]); err=abs(ph-np.array(ex)[X]).max()/EPS
    nk=len({tuple(sorted((min(a,L-a),min(b,L-b)))) for a,b in cells})
    print('L',L,'largest phase error %.0f u'%err,' allowance is at least %d u'%(2*(16*nk+16+200)))
for L,v in ((4,'0'),(4,'1/2'),(4,'11/20'),(4,'50'),(6,'1/2')):
    P=certify.problem('square',L,v,log=lambda *a,**k:None); d=pickle.load(open(f'out/{certify.name("square",L,v)}.pkl','rb'))
    Z=[[(z+z.T)/2 for z in q] for q in d['Z']]; lam=d['lam']
    # energy vector c
    ce={}; keys=P.keys; row,key,val=P.expand([3]*len(P.int_bonds),[(0,)*5]*len(P.int_bonds),[4]*len(P.int_bonds),[(a,b,0,0,0) for a,b,_ in P.int_bonds],kind=0)
    for r,k in zip(row,key): ce[int(k)]=ce.get(int(k),0)+Fraction(3,4)*int(P.int_bonds[r,2])/(P.lat.n*P.unit)
    q=max(abs(Fraction(float(P.c[np.searchsorted(keys,np.uint64(k))]))-x)/x for k,x in ce.items())
    # coefficients in long double with exact phases
    LD=np.longdouble; tot=np.array(P.c,LD); 
    for k,x in ce.items(): tot[np.searchsorted(keys,np.uint64(k))]=LD(x.numerator)/LD(x.denominator)
    cs=[complex(0)]; N=L*L
    co=np.array([LD(str(mp.cos(2*mp.pi*q/L))) for q in range(L)]); si=np.array([LD(str(mp.sin(2*mp.pi*q/L))) for q in range(L)])
    cnt=[]
    for b,A,Zb in zip(P.blocks,P.A,Z):
        R=np.zeros((b.n,b.n,N),LD)
        for k,(W,z) in enumerate(zip(b.real,Zb)):
            W=W.toarray(); wr,wi=W.real.astype(LD),W.imag.astype(LD); z=z.astype(LD); nz=lambda M:M
            ar,ai=wr@z,wi@z; Qr=ar@wr.T+ai@wi.T; Qi=wr@z@wi.T-wi@z@wr.T
            for r in range(N):
                m=((r//L)*(b.k[k]//L)+(r%L)*(b.k[k]%L))%L
                R[:,:,r]+=(Qr*co[m]-Qi*si[m])*LD(b.star[k])/N
        g=np.zeros(A.shape[0],LD); np.add.at(g,b.gather.ravel(),(R*b.sign).ravel()); C=A.tocoo()
        np.add.at(tot,C.col,-C.data.astype(LD)*g[C.row])
        c=np.bincount(b.gather.ravel(),minlength=A.shape[0]); cnt.append((int(c.max()),b.gather.size//A.shape[0]*16+200))
    B=P.B.tocoo(); np.add.at(tot,B.col,-B.data.astype(LD)*np.asarray(lam)[B.row].astype(LD))
    r=certify.solve.floor(P,Z,lam)[1]; real=abs(tot-r).astype(float); al=proof.rounding(P,Z,lam)
    hp=float(tot[0]-(P.most[1:]*abs(tot[1:])).sum())
    print(L,v,'c: worst relative error %.1f u (allowed 8 u)'%(float(q)/EPS),'| coefficients: worst error/allowance %.3f, sum of errors %.1e vs allowance %.1e'%((real/np.maximum(al,1e-300)).max(),(P.most*real).sum(),(P.most*al).sum()),
      '| high-precision floor minus proved %.1e'%(hp-d['bound']),'| copies per entry',cnt[0],flush=True)
