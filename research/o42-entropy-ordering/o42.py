import itertools, json, math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

def ground(Nb, V0=0.35, decay=0.55, U=1.2, D=1.0):
    # sites: 0 impurity, 1..Nb bath. spin orbitals 2*site+spin
    eps_bath = np.linspace(-D, D, Nb+2)[1:-1] if Nb>1 else np.array([0.0])
    # hybridizations strongest near Fermi level
    V = V0*np.exp(-np.abs(eps_bath)/decay)
    ns = Nb+1; norb = 2*ns; ne = ns  # half filling
    basis=[]; index={}
    for occ in itertools.combinations(range(norb), ne):
        if sum(1 for o in occ if o%2==0)!=sum(1 for o in occ if o%2==1): continue
        mask=sum(1<<o for o in occ); index[mask]=len(basis); basis.append(mask)
    basis=np.array(basis); dim=len(basis)
    rows=[];cols=[];vals=[]
    def add(i,j,v):
        rows.append(i);cols.append(j);vals.append(v)
    for j,mask in enumerate(basis):
        occ=[o for o in range(norb) if mask>>o &1]
        e=0.0
        for o in occ:
            site=o//2
            e += (-U/2 if site==0 else eps_bath[site-1])
        if (mask&1) and (mask&2): e+=U
        add(j,j,e)
        # hopping impurity <-> bath, same spin
        for b in range(1,ns):
            for spin in range(2):
                a=spin; c=2*b+spin
                for src,dst in [(a,c),(c,a)]:
                    if (mask>>src &1) and not (mask>>dst &1):
                        # fermion sign: parity of occupied between src and dst
                        lo,hi=min(src,dst),max(src,dst)
                        between=sum(1 for o in occ if lo<o<hi)
                        sign=-1.0 if between%2 else 1.0
                        newmask=mask ^ (1<<src) ^ (1<<dst)
                        i=index.get(newmask)
                        if i is not None: add(i,j,-V[b-1]*sign)
    H=sparse.csr_matrix((vals,(rows,cols)),shape=(dim,dim))
    evals,evecs=eigsh(H,k=1,which='SA')
    psi=np.zeros(2**norb)
    psi[basis]=evecs[:,0]
    return float(evals[0]), psi, eps_bath, V

def profile(psi, Nb, order):
    # order: list of site ids in MPS sequence. Tensor axes per site dim4.
    ns=Nb+1
    # psi index bits: orbital 2*site+spin. Reshape to [2]*2ns with axis o = bit o (little endian -> reverse)
    t=psi.reshape([2]*(2*ns))  # axis0 = highest bit? numpy reshape: last axis fastest = bit0
    # axis for orbital o is (2ns-1-o)
    axes=[]
    for site in order:
        axes += [2*ns-1-(2*site), 2*ns-1-(2*site+1)]
    t=np.transpose(t, axes).reshape([4]*ns)
    ents=[]; disc={}
    for cut in range(1,ns):
        m=t.reshape(4**cut, 4**(ns-cut))
        s=np.linalg.svd(m, compute_uv=False); p=s**2; p=p[p>1e-15]
        ents.append(float(-np.sum(p*np.log(p))))
        for chi in (16,64,256):
            disc.setdefault(str(chi),[]).append(float(1-np.sum(p[:chi])))
    return ents, {k: {"max":max(v),"sum":sum(v)} for k,v in disc.items()}

results={}
for Nb in (5,7,9):
    for decay in (0.35,0.8):
        E,psi,eps,V=ground(Nb,decay=decay)
        bath=list(range(1,Nb+1))
        vdesc=sorted(bath,key=lambda b:-abs(V[b-1]))
        orders={
          "vdesc":[0]+vdesc,
          "vasc":[0]+vdesc[::-1],
          "energy":[0]+sorted(bath,key=lambda b:eps[b-1]),
          "fork_center": vdesc[1::2][::-1]+[0]+vdesc[0::2],
          "interleave_energy":[0]+[bath[i] for i in np.argsort(np.abs(eps))],
        }
        key=f"Nb{Nb}_decay{decay}"
        results[key]={"E":E,"eps":eps.tolist(),"V":V.tolist(),"orders":{}}
        for name,order in orders.items():
            ents,disc=profile(psi,Nb,order)
            results[key]["orders"][name]={"order":order,"entropy":ents,"max_entropy":max(ents),"sum_entropy":sum(ents),"discarded":disc}
            print(key,name,"Smax %.4f Ssum %.4f disc64max %.3e"%(max(ents),sum(ents),disc["64"]["max"]))
json.dump(results,open("/home/hatch/workspace/qmbl-o42-entropy/results.json","w"),indent=1)
