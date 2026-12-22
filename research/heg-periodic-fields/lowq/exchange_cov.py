"""Pauli null for inversion-symmetric occupied momentum sets. All momenta are integer labels."""
import numpy as np,json
from itertools import product
from pathlib import Path
import forecast128 as fc
import spin
def write(tag,out):
    Path('lowq/data/'+tag+'.json').write_text(json.dumps(out,indent=1,allow_nan=False,default=lambda x:x.tolist())+'\n')
def occ120(t):
    v=(spin.grid+np.array(t)/2)@spin.B;ix=np.argsort((v*v).sum(1))
    assert np.linalg.norm(v[ix[60]])>np.linalg.norm(v[ix[59]])+1e-7
    return spin.grid[ix[:60]]
def occ64():
    from cells import a
    k=np.array(list(product(range(7),range(-6,7))))
    v=(k+[.5,0])@np.linalg.inv((8*a).T)*2*np.pi
    u=k[np.argsort(np.round((v*v).sum(1),10),kind='stable')[:16]]
    return np.r_[u,-u-[1,0]]
def covariance(K,Y,X):
    # Connected part counts crossed double excitations. Each occupation is zero or one.
    n=2*len(K);H=np.zeros((256,256),bool);H[tuple(K.T)]=True
    def occ(z):return H[z[...,0],z[...,1]]
    assert max(abs(np.r_[Y,X]).ravel())<55
    yp=K[None]+Y[:,None];holes=~occ(yp)
    s=holes.mean(1)
    C=np.zeros((len(Y),len(X)))
    for j,p in enumerate(X):
        for x in (p,-p):
            c=(occ(yp+x)&holes&(~occ(K+x))[None]).sum(1)
            C[:,j]-=2*c/n**2
            C[:,j]+=s*s*(Y==x).all(1)
    return C,s
def fock(K,p):
    n=len(K);state=tuple(sorted((i,j,s) for i,j in K for s in [0,1]))
    def act(d,k):
        out={}
        for st,w in d.items():
            for l,(a,b,s) in enumerate(st):
                t=(a+k[0],b+k[1],s)
                if t in st:continue
                rem=st[:l]+st[l+1:];r=sum(x<t for x in rem)
                new=rem[:r]+(t,)+rem[r:];out[new]=out.get(new,0)+(-1)**(l+r+s)*w
        return {k:v for k,v in out.items() if v}
    z=act(act({state:1},p),-p);z.pop(state,None)
    return z
def validate():
    K=np.array([p for p in product(range(-2,3),repeat=2) if np.dot(p,p)<=4]);n=2*len(K)
    Q=np.array([(1,0),(1,-1),(1,1),(2,0),(3,1),(2,2),(4,2),(5,0),(6,-1)])
    C,S=covariance(K,Q,Q)
    W=[fock(K,p) for p in Q]
    exact=np.array([[sum(x*y.get(k,0) for k,x in d.items()) for y in W] for d in W])
    diff=abs(C*n**2-exact).max();assert diff<1e-9,diff
    return dict(n=n,queries=Q,integer=exact,error=diff)
def report(n,Ks,g,q,v,idx1,idx0):
    lo=q<3.;X=g[lo];F=[];mat=[];h=[]
    for K in Ks:
        C,s=covariance(K,g,X)
        assert np.all(s[~lo]==1)
        assert np.max(abs(C[lo]-C[lo].T))<1.e-12
        # Independent verification by the uniform charge convolution in the high block.
        H=np.zeros((256,256));shift=(K[:,None]-K[None]).reshape(-1,2)
        np.add.at(H,tuple(shift.T),-2/n**2)
        def val(t):return H[t[:,:,0],t[:,:,1]]
        C0=val(g[~lo,None]+X)+val(g[~lo,None]-X)
        h.append(abs(C0-C[~lo]).max());assert h[-1]<1.e-12
        F.append(s);mat.append(C)
    C=np.mean(mat,0);S=np.array(F)
    vals=np.linalg.eigvalsh(C[lo]);assert vals.min()>0.
    op=np.linalg.solve(C[lo],C[~lo].T).T
    dx=S[idx1]-S[idx0]
    def parts(x):return [x.real,x.imag]
    return dict(n=n,maxFreeQ=q[np.any(S<1,0)].max(),overlapError=max(h),eig=[vals.min(),vals.max()],
        lastNonzero=q[~lo][np.any(C[~lo]!=0,1)].max(),free=parts(dx@v),exactTail=parts(dx[~lo]@v[~lo]),
        tiltTail=parts(v[~lo]@op@dx[lo]),
        chi=n*(v[lo].conj()@C[lo]@v[lo]).real)
if __name__=='__main__':
    out={'test':validate()}
    for n in [120,128]:
        if n==128:g,q,v=fc.g,fc.q,fc.v;Ks=[fc.occupy(t) for t in fc.twists]
        else:g,q,v=spin.g,spin.q,spin.weights();Ks=[occ120(t) for t in ([1,0],[1,1],[0,1])]
        out[str(n)]=report(n,Ks,g,q,v,1,2 if n==120 else 0)
        print(n,out[str(n)],flush=True)
    write('exchange',out)
