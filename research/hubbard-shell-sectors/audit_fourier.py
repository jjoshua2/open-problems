"""Cross-check the exact proof with integer Fourier columns in the site basis.

z^3 = 1, z^2 = -1-z. Each column is represented by two integer arrays.
Use unnormalized 2x2 minors for each spin. Verify both operator identities on
every momentum, including symmetry-related ones omitted in the sign proof.
"""
import itertools as it
import numpy as np
from scipy.sparse import csr_matrix
from sectors import block

def site_data():
    sites=list(it.product(range(3),repeat=2))
    pairs=list(it.combinations(range(9),2))
    # Independent one-particle adjacency for C3 x C3. Each row has four neighbors.
    h=np.array([[-int((a[0]==b[0])^(a[1]==b[1])) for b in sites] for a in sites])
    assert np.all(h.sum(1)==-4)
    # Antisymmetrized two-particle kinetic operator, h (wedge) 1 + 1 (wedge) h.
    t=np.array([[h[i,k]*(j==l)-h[i,l]*(j==k)-h[j,k]*(i==l)+h[j,l]*(i==k)
                 for k,l in pairs] for i,j in pairs])
    d=np.array([[len(set(a)&set(b)) for b in pairs] for a in pairs])
    phases=np.asarray(sites)@np.asarray(sites).T
    z=np.array([[1,0],[0,1],[-1,-1]])
    minor=np.array([[z[(phases[i,k]+phases[j,l])%3]-z[(phases[i,l]+phases[j,k])%3]
                    for k,l in pairs] for i,j in pairs])
    a=minor[:,:,0];b=minor[:,:,1]
    assert np.array_equal((a-b).T@a+b.T@b,81*np.eye(len(a),dtype=np.int64))
    assert np.all(a.T@b==b.T@a)
    return sites,pairs,t,d,a,b

def audit():
    if not __debug__:raise RuntimeError('Assertions required')
    from scipy.sparse import kronsum
    sites,pairs,t,d,a,b=site_data()
    site=kronsum(csr_matrix(t),csr_matrix(t),format='csr')
    charges=9*d.reshape(-1,1)
    total=0
    for k,p in it.product(sites,[1,-1]):
        K,V,w,columns=block(k,p)
        z0=[];z1=[]
        for i,j in columns:
            l,r=pairs.index(i),pairs.index(j)
            P=np.outer(a[:,l],a[:,r])-np.outer(b[:,l],b[:,r])
            R=np.outer(a[:,l],b[:,r])+np.outer(b[:,l],a[:,r])-np.outer(b[:,l],b[:,r])
            if l!=r:
                P=P+p*P.T;R=R+p*R.T
            z0.append(P.ravel());z1.append(R.ravel())
        for Z in (z0,z1):
            Q=np.array(Z,dtype=np.int64).T
            assert np.max(abs(Q))<=24 and np.max(abs(V))<=36
            assert np.all(site@Q==Q*K.diagonal()[None,:])
            assert np.all(Q*charges==(csr_matrix(V.T)@Q.T).T)
        total+=len(K)
    assert total==1296
    print(f'Checked T and 9D on all {total} independent Fourier columns over Z[z], z^2+z+1=0.')
if __name__=='__main__':audit()
