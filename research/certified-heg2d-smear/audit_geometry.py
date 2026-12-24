"""Independent geometry validation against pinned QMBL hf.mjs cellVectors formula."""
import numpy as np,json,itertools,math
r=json.load(open('registry.json'));m=json.load(open('metadata.json'))
by={x['instance_id']:x for x in m['instances']};maxerr=0.
for d in r['certificates']:
    x=by[d['id']];p=x['params'];N=x['n_sites'];rs=p['rs']
    # Actual rows of QMBL cellVectors(2,cell) at commit 8f93cdc5, hf.mjs blob 531d01d...
    raw=np.array([[1.,0],[0,1.]]) if x['lattice']=='square' else np.array([[1.,0],[.5,math.sqrt(3)/2]])
    A=raw * math.sqrt(math.pi*N*rs**2/np.linalg.det(raw))
    B=2*math.pi*np.linalg.inv(A).T
    assert np.max(abs(A@B.T-2*math.pi*np.eye(2)))<1e-10
    M=d['kinetic_grid_R']+2
    n=np.array(list(itertools.product(range(-M,M+1),repeat=2)))
    q2=np.sort(np.sum((n@B)**2,axis=1))
    val=(q2[:p['N_up']].sum()+q2[:p['N_dn']].sum())/(2*N)
    e=abs(val-d['kinetic_lower']);maxerr=max(e,maxerr)
    assert e<1e-12*max(1,abs(val))
print('All 73 actual reciprocal-vector Pauli minima match; maximum float discrepancy',maxerr)
