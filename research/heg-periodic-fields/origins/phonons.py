"""Finite periodic triangular and BCC Coulomb crystals. Ewald tensors and cubic resolvent."""
from pathlib import Path
import numpy as np,json,sys
from scipy.special import gammaincc,erfc
from itertools import product,combinations
dest=Path('origins/data')
def grid(d,m):
    if d==3:
        B=(8*np.pi/3)**(1/3)*np.eye(3)
    else:B=np.sqrt(2*np.pi/np.sqrt(3))*np.array([[1,0],[.5,np.sqrt(.75)]])
    p=np.array(list(product(range(m),repeat=d)))
    k=p.copy()
    if d==3:
        p=np.vstack([p,p+.5]);k=np.vstack([k,k+[m,0,0]])
    L=m*B
    x=p@B;w=2*np.pi*k@np.linalg.inv(L.T)
    return x,L,k,w
def tensors(x,L,b=4.):
    # Off-site derivatives of the periodic Green function.
    n,d=x.shape;V=np.linalg.det(L);alpha=b/L[0,0]
    p=(x@np.linalg.inv(L)+.5)%1-.5;p=p@L
    size=int(np.ceil(7.5/alpha/np.linalg.svd(L,compute_uv=False).min()+1))
    dif=[None,None]+[np.zeros((n,)+(d,)*t) for t in range(2,5)]
    I=np.eye(d)
    for shift in product(range(-size,size+1),repeat=d):
        z=p+np.array(shift)@L
        r=np.linalg.norm(z,axis=1);mask=(r>1e-12)&(r<7.5/alpha)
        if not mask.any():continue
        y=z[mask];r=r[mask];q=(r*alpha)**2
        a=[None]+[c*gammaincc(i+.5,q)/r**(2*i+1) for i,c in enumerate([-1,3,-15,105],1)]
        yy=y[:,:,None]*y[:,None,:]
        dif[2][mask]+=a[1][:,None,None]*I+a[2][:,None,None]*yy
        dif[3][mask]+=np.einsum('n,ni,njk->nijk',a[3],y,yy)+sum(np.einsum('n,n'+k+','+'ijk'.replace(k,'')+'->nijk',a[2],y,I) for k in 'ijk')
        dif[4][mask]+=np.einsum('n,nij,nkl->nijkl',a[4],yy,yy)+sum(np.einsum('n,n'+i+j+','+'ijkl'.replace(i,'').replace(j,'')+'->nijkl',a[3],yy,I) for i,j in combinations('ijkl',2))+sum(np.einsum('n,i'+k+','+'jkl'.replace(k,'')+'->nijkl',a[2],I,I) for k in 'jkl')
    R=2*np.pi*np.linalg.inv(L.T)
    h=int(np.ceil(15*alpha/np.linalg.svd(R,compute_uv=False).min()))
    v=np.array(list(product(range(-h,h+1),repeat=d)))@R
    k=np.linalg.norm(v,axis=1);sel=(k>0)&(k<15*alpha)
    v=v[sel];k=k[sel];z=k/(2*alpha)
    w=(4*np.pi*np.exp(-z*z)/k**2 if d==3 else 2*np.pi*erfc(z)/k)/V
    phase=p@v.T
    M=v
    for t in [2,3,4]:
        M=(M[:,:,None]*v[:,None,:]).reshape(len(v),-1)
        dif[t]+=(((np.sin(phase) if t==3 else np.cos(phase))*w)@M).reshape(dif[t].shape)*(-1 if t==2 else 1)
        dif[t][0]=0
    return dif[2:]
def modes(d,m,b=4.):
    x,L,k,w=grid(d,m);n=len(x)
    A,T,U=tensors(x,L,b);phase=w@x.T
    c=1-np.cos(phase)
    D=(c@A.reshape(n,-1)).reshape(n,d,d)
    val,P=np.linalg.eigh(D);assert val[1:].min()>0
    freq=np.sqrt(val)
    inv=np.zeros_like(freq);inv[1:]=1/freq[1:]
    beta=(P*inv[:,None,:])@P.swapaxes(1,2)
    gam=(c.T@beta.reshape(n,-1)/n).reshape(n,d,d)
    return x,L,k,w,A,T,U,phase,P,freq,gam
def project(z,pol):
    for v in pol:
        z=np.einsum('...abc,...ai->...bci',z,v)
    return z
def resolve(d,m,b=4.,cross=False):
    x,L,k,w,A,T,U,phase,P,omega,G=modes(d,m,b);n=len(x)
    shell=np.linalg.norm(x-np.rint(x@np.linalg.inv(L))@L,axis=1)
    ann=shell[1:].min()
    zpe=omega.sum()/(2*n)
    fourth=np.einsum('nijkl,nij,nkl->',U,G,G)/16
    J=(np.sin(phase)@T.reshape(n,-1)).reshape(T.shape)
    # Momentum conservation removes one independent wavevector.
    cub=0.;mom=np.zeros(8);l=0
    length=max(1,16384//n)
    for start in range(1,n,length):
        i=np.arange(start,min(n,start+length))[:,None];j=np.arange(1,n)[None,:]
        need=-k[i]-k[j];h=np.ravel_multi_index(np.moveaxis(need%m,-1,0),(m,)*d)
        if d==3:h+=m**3*((need//m).sum(-1)%2)
        a,b1=np.nonzero(h);p=i[a,0];q=j[0,b1];r=h[a,b1]
        amp=project(J[p]+J[q]+J[r],(P[p],P[q],P[r]))
        op=omega[p,:,None,None];oq=omega[q,None,:,None];orr=omega[r,None,None,:]
        den=op+oq+orr
        weight=amp**2/(48*n*n*op*oq*orr)
        cub-=np.sum(weight/den)
        for h0 in range(len(mom)):
            mom[h0]+=weight.sum();weight*=den
        l+=len(r)
    assert l==(n-1)*(n-2)
    cost=[]
    for b0 in range(1,5):
        H=mom[1:][np.add.outer(np.arange(b0),np.arange(b0))]
        z=np.linalg.solve(H,mom[:b0])
        cost.append(dict(poly=z.tolist(),fraction=-float(z@mom[:b0])/cub))
    v=dict(d=d,m=m,n=n,zpe=zpe,quartic=fourth,cubic=cub,eta=fourth+cub,poly=cost,
           lindemann=float(np.sqrt(np.trace(G.mean(0))/2)/ann),kohn=float(np.max(abs((omega[1:]**2).sum(1)-3))) if d==3 else None,
           energy={str(r):( (-.895929255681764 if d==3 else -1.106103)/r+zpe/r**1.5+(fourth+cub)/r**2)*1e6 for r in [30,40,60,90,100,120,140]})
    if cross:
        # Independent Cartesian transform, no wavevector or parity selection.
        coord=np.rint(x@np.linalg.inv(L)*(2*m)).astype(int)
        ids={tuple(a):i for i,a in enumerate(coord)}
        index=np.array([[ids[tuple(z)] for z in (coord-a)%(2*m)] for a in coord])
        H=-A[index];H[np.arange(n),np.arange(n)]=A.sum(0)
        eig,B=np.linalg.eigh(H.transpose(0,2,1,3).reshape(d*n,d*n))
        u=np.sqrt(eig[d:]);B=B[:,d:];M=len(u)
        np.testing.assert_allclose(u,np.sort(omega[1:].ravel()),atol=1e-11)
        C=np.zeros((d*n,)*3)
        for i in range(n):
            for j in range(i):
                D=B[d*i:d*i+d]-B[d*j:d*j+d]
                tid=index[j,i]
                if i==1:np.testing.assert_allclose((D/u)@D.T/2,G[tid],atol=1e-10)
                for a0,a1,a2 in product((i,j),repeat=3):
                    C[d*a0:d*a0+d,d*a1:d*a1+d,d*a2:d*a2+d]+=(-1)**sum(k0==j for k0 in (a0,a1,a2))*T[tid]
        for _ in range(3):C=np.moveaxis(np.tensordot(C,B,axes=(-1,0)),-1,0)
        assert abs(np.einsum('ijj,j->i',C,1/u)).max()<1e-10
        den=u[:,None,None]+u[None,:,None]+u[None,None,:]
        val=-np.sum(C**2/(u[:,None,None]*u[None,:,None]*u[None,None,:]*den))/(48*n)
        v['cartError']=float(abs(val-cub));assert abs(val-cub)<1e-10
        dif=tensors(x,L,5.1)
        v['alphaError']=max(np.max(abs(a-b2)) for a,b2 in zip([A,T,U],dif));assert v['alphaError']<1e-10
    print(d,n,np.round([zpe,fourth,cub,fourth+cub,cost[0]['poly'][0],*[t['fraction'] for t in cost]],8),flush=True)
    return v
if __name__=='__main__':
    data=[resolve(d,m,cross=m<=3) for d,ms in [(3,[2,3,4,5,6,7,8]),(2,[3,4,6,8,12,16,24,32])] for m in ms]
    (dest/'phonons.json').write_text(json.dumps(data,indent=1))
