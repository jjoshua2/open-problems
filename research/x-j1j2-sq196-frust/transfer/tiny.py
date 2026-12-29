"""Exhaustive independent sign, polynomial, local-energy and sampler tests."""
import ctypes as ct
import itertools,json
import numpy as np
from scipy.sparse import coo_matrix
import pair,cells

def test():
    up=np.array(list(itertools.combinations(range(16),8)))
    x=np.full((len(up),16),-1,np.int32)
    x[np.arange(len(x))[:,None],up]=1
    dn=np.where(x<0)[1].reshape(len(x),8)
    # Construct sparse H from spin exchanges and the diagonal S_z S_z term.
    _,_,edges,J=cells.cell("sq-4x4-0.6")
    bits=((x>0)@(1<<np.arange(16)))
    address=np.full(2**16,-1)
    address[bits]=np.arange(len(x))
    diagonal=np.zeros(len(x))
    rows=[]; cols=[]; data=[]
    for (i,j),coupling in zip(edges,J):
        diagonal+=coupling*x[:,i]*x[:,j]/4
        r,=np.where(x[:,i]!=x[:,j])
        c=address[bits[r]^(1<<i)^(1<<j)]
        assert np.min(c)>=0
        rows.extend(r);cols.extend(c);data.extend([coupling/2]*len(c))
    H=coo_matrix((data,(rows,cols)),shape=(len(x),len(x))).tocsr()
    H.setdiag(diagonal)
    assert (H-H.T).nnz==0
    rng=np.random.default_rng(3100)
    A=rng.normal(size=(16,16))
    f=(A+A.T)/6
    u,d,v=np.linalg.svd(f[:8,8:])
    d[-1]=1.e-10
    f[:8,8:]=(u*d)@v
    f[8:,:8]=f[:8,8:].T
    tw=np.array([.27,-.86,5.,.023,1.5,.2,0,1.e-9])
    host=np.linalg.det(f[up[:,:,None],dn[:,None,:]])*(-1.)**up.sum(axis=1)
    M=H@host-tw[1]*host
    psi=host-.8*tw[0]*M+.64*tw[3]*(H@M-tw[1]*M-tw[4]*host)
    hp=H@psi
    exact=(psi@hp)/(psi@psi)/16
    c=pair.Cell(16,edges,J,f)
    a=np.zeros((len(x),3))
    fn=ct.CDLL('./tiny.so').tiny
    fn.argtypes=[pair.ip,pair.ip,pair.dp,pair.dp,pair.dp,pair.ip,ct.c_int,pair.dp]
    fn.restype=None
    fn(c.bi,c.bj,c.J,c.f,tw,x,len(x),a)
    measured=a[:,0]
    err=abs(a[:,1]-hp/psi)/16
    # Compare H psi too, as an absolute check near nodes of the dressed state.
    result=dict(configurations=len(x),exact_energy_per_site=exact,
                native_energy_per_site=(measured**2@a[:,1])/(measured@measured)/16,
                max_normalized_amp_error=max(abs(psi-measured))/max(abs(psi)),
                max_normalized_Hpsi_error=max(abs(hp-measured*a[:,1]))/max(abs(hp)),
                sign_disagreements=int(np.sum(psi*measured<0)),max_absolute_local_error=max(err),
                stressed_config_error=err[0],shifts=int(a[:,2].sum()))
    print(json.dumps(result,indent=2))
    assert result['sign_disagreements']==0 and result['shifts']>0
    assert abs(result['native_energy_per_site']-exact)<1.e-9
    assert result['max_normalized_amp_error']<1.e-8
    assert result['max_normalized_Hpsi_error']<1.e-8
    assert err[0]<1.e-7
    np.savez_compressed('tiny.npz',f=f,tw=tw,name='sq-4x4-0.6',x=x[::400][:32])


if __name__=='__main__':
    test()
