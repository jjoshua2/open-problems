# SPDX-License-Identifier: Apache-2.0
"""Factor the integration-by-parts estimator into physical terms.
Map intercept = baseline local energy + potential shift + metric shift + divergence.
No duration is absorbed in any amplitude here.
"""
from forecast import dims,targets,np,Path
from generate import fields,features,energy,dot,mul,tau50,potential,chunk
from equations import unpack,evaluate
from response import spectral
import time,sys

ids=[0,1,6,7]


def batch(k,raw,steps=8,check=False,early=False,derivatives=False):
    n,r,_=dims(k)
    L=r*np.sqrt(np.pi*n)
    s=1e6/(2*n*L**2)
    x=raw[:,2:2+2*n].copy().reshape(-1,n,2)
    u=raw[:,2+2*n:].copy()
    F,G=features(x,L,r)
    F,G=F[:,ids],G[:,:,ids]
    # Isolate the rs dependence of softening. Hold core/rs at the rs=10 value.
    t=tau50*(r/50)**1.5
    V,B=potential(x,L,t*np.sqrt(r/10))
    f=np.column_stack([F,-t*V[:,2],F@spectral])
    g=np.concatenate([G,-t*B[:,:,2:3],(G@spectral)[:,:,None]],axis=2)
    if derivatives:
        for j,dt in enumerate([-.001,.001],4):
            V,B=potential(x,L,t*np.exp(-dt/2))
            f[:,j]=-t*V[:,2]
            g[:,:,j]=-t*B[:,:,2]
    y=x.copy()
    R=np.concatenate([u[:,:,None],g],axis=2)
    v=u.copy()
    Jtot=np.broadcast_to(np.eye(2*n),(len(x),2*n,2*n)).copy()
    div=np.zeros(len(x))
    ld=div.copy()
    out=[]
    for j in range(1,4 if early else steps+1):
        _,_,D,H,T=fields(y,v,n/26)
        J=np.eye(2*n)+H/steps
        sign,a=np.linalg.slogdet(J)
        assert (sign==1).all()
        ld+=a
        inv=np.linalg.inv(J)
        div-=s*np.einsum('nij,nij->n',inv,T)/steps
        R=inv@R
        v=mul(J,v)
        Jtot=J@Jtot
        y+=D.reshape(y.shape)/steps
        if j==steps//2 and not derivatives:
            # Midpoint amplitude for the full map. Pull gradient back to the preimage.
            mid,mg=features(y,L,r)
            f[:,-1]=mid[:,ids]@spectral
            g[:,:,-1]=mul(Jtot.transpose(0,2,1),mg[:,:,ids]@spectral)
            R[:,:,-1]=mg[:,:,ids]@spectral
        if j not in ((1,2,3) if early else (steps//8,steps//4,steps//2,steps)):
            continue
        a,U=R[:,:,0],R[:,:,1:]
        parts=np.column_stack([ld,raw[:,0],1e6*(energy(y,L)-energy(x,L)),
                               s*(dot(a,a)-dot(u,u)),div])
        m=2*s*(np.einsum('ni,nij->nj',a,U)-np.einsum('ni,nij->nj',u,g))
        K=s*(U.transpose(0,2,1)@U)
        out.append(np.column_stack([parts,f,m,K[:,*np.triu_indices(6)]]))
    z=np.stack(out,axis=1)
    if check:
        old=chunk(n,r,L,1.,x,u,u,raw[:,0],np.zeros(len(x)),True)
        for i in [0,1]:
            d=.5*(i+1)
            orig=unpack(old[:,None,i])
            new=row(z[:,None,i+2])
            for b in [.5,1.]:
                np.testing.assert_allclose(evaluate(new,b*np.r_[spectral,0.,0.]),
                            evaluate(orig,b/d*np.eye(8)[ids].T@spectral),rtol=0,atol=2e-7)
    return z


def row(z):
    K=np.empty((*z.shape[:2],6,6))
    i,j=np.triu_indices(6)
    K[:,:,i,j]=K[:,:,j,i]=z[:,:,17:]
    return z[:,:,0],z[:,:,1:5].sum(-1),z[:,:,5:11],z[:,:,11:17],K


def run(k,folder='draws',steps=8):
    t=time.process_time()
    r=np.load(Path(folder,k+'.npz'))['rows']
    flat=r.reshape(-1,r.shape[-1])
    z=np.vstack([batch(k,flat[i:i+32],steps,i==0 and steps==8)
                 for i in range(0,len(flat),32)]).reshape(*r.shape[:2],4,-1)
    assert np.isfinite(z).all()
    np.savez_compressed(Path(folder,k+'_'+str(steps)+'.npz'),z=z)
    print(k,steps,time.process_time()-t,flush=True)


if __name__=='__main__':
    for k in targets:
        run(k)
