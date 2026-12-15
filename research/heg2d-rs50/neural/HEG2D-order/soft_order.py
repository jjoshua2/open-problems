# SPDX-License-Identifier: Apache-2.0
"""Resolve the unstable displacement by Fourier component and polarization."""
from relax_order import value
from crystal_order import sites
from peaks_order import *
def compute():
    X=sites('oblique')[0];y=X.ravel()
    eps=1.e-6
    H=np.stack([(value(y+h)[1]-value(y-h)[1])/(2*eps) for h in np.eye(52)*eps])
    ev,u=np.linalg.eigh((H+H.T)/2)
    # Include only the shortest representative of each +/- momentum modulo the Bravais reciprocal lattice.
    Q=np.array([[3,-4],[5,2]])
    freq=[]
    for k in sorted(waves,key=lambda q:q@q):
        if any(np.allclose(v,np.rint(v)) for h in [np.zeros(2)]+freq for v in [(h+k)@np.linalg.inv(Q),(h-k)@np.linalg.inv(Q)]):continue
        freq.append(k)
    z=np.exp(2j*np.pi*X@np.array(freq).T)/np.sqrt(26)
    modes=u[:,:2].reshape(26,2,2)
    component=np.einsum('iq,iad->qad',z,modes)
    weight=(abs(component)**2).sum((1,2))
    q=freq[np.argmax(weight)]
    e=component[np.argmax(weight)]
    Xr=np.load(root/'relax.npz')['x'][64]
    d=Xr-X;d-=d.round();d-=d.mean(0)
    harmonic=(np.linalg.norm(u[:,:2].T@d.ravel())/np.linalg.norm(d))**2
    print('soft',q,weight.max(),abs(e.T@q).dot(abs(e.T@q))/(q@q)/weight.max(),'fraction',harmonic)
    p=abs(project(Xr[None])[0])**2
    R=waves[np.argsort(-p)[:6]]
    print(R,p[np.argsort(-p)[:6]])
    return dict(q=q.tolist(),weight=weight.max(),longitudinal=np.sum(abs(e.T@q)**2)/(q@q)/weight.max(),fraction=harmonic)
if __name__=='__main__':(root/'soft.json').write_text(json.dumps(compute(),indent=2))
