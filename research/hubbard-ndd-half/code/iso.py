import numpy as np
from scan import build, gs

def isolated_stats(L, bc, U):
    Dv,Ndd,ends,K=build(L,bc,L//2,L//2)
    e,v=gs(K,Dv,U,k=1)
    # rebuild states? build doesn't return states. recompute from scratch by copying logic
    return

# modify: recompute states
from scan import popcount

def states_of(L,nup,ndn):
    ups=[u for u in range(1<<L) if popcount(u)==nup]
    dns=[d for d in range(1<<L) if popcount(d)==ndn]
    return [(u,d) for u in ups for d in dns]

def analyze(L,bc,U):
    Dv,Ndd,ends,K=build(L,bc,L//2,L//2)
    states=states_of(L,L//2,L//2)
    assert len(states)==len(Dv)
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    neigh=[[] for _ in range(L)]
    for i,j in bonds:
        neigh[i].append(j); neigh[j].append(i)
    isoD=np.zeros(len(states))  # doubles with no defect neighbor
    isoH=np.zeros(len(states))
    adjD=np.zeros(len(states))
    dh=np.zeros(len(states)); dd=np.zeros(len(states)); hh=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        occ=[]
        for i in range(L):
            occ.append(((up>>i)&1)+((dn>>i)&1))
        defect=[o!=1 for o in occ]
        for i in range(L):
            if occ[i]==2 and not any(defect[j] for j in neigh[i]):
                isoD[n]+=1
            if occ[i]==0 and not any(defect[j] for j in neigh[i]):
                isoH[n]+=1
            if occ[i]==2 and any(defect[j] for j in neigh[i]):
                adjD[n]+=1
        for i,j in bonds:
            if defect[i] and defect[j]:
                pair=tuple(sorted((occ[i],occ[j])))
                if pair==(0,2): dh[n]+=1
                elif pair==(2,2): dd[n]+=1
                elif pair==(0,0): hh[n]+=1
    e,v=gs(K,Dv,U,k=1)
    w=v[:,0]**2
    D=float(w@Dv)
    print(f'{bc}{L} U={U} D={D:.5f} Ndd={float(w@Ndd):.5f} r={float(w@Ndd)/D:.5f} isoD={float(w@isoD):.5f} isoH={float(w@isoH):.5f} dh={float(w@dh):.5f} dd={float(w@dd):.5f} hh={float(w@hh):.5f} isoD/D={float(w@isoD)/D:.5f}')

for L,bc in [(6,'O'),(6,'P'),(8,'O'),(8,'P'),(10,'O')]:
    for U in [0,1,2,4,6,8,16]:
        analyze(L,bc,U)
