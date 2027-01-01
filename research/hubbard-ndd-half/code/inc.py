import numpy as np
from scan import build, gs, popcount

def states_of(L,nup,ndn):
    ups=[u for u in range(1<<L) if popcount(u)==nup]
    dns=[d for d in range(1<<L) if popcount(d)==ndn]
    return [(u,d) for u in ups for d in dns]

def run(L,bc,U):
    Dv,Ndd,ends,K=build(L,bc,L//2,L//2)
    states=states_of(L,L//2,L//2)
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    neigh=[[] for _ in range(L)]
    for i,j in bonds:
        neigh[i].append(j); neigh[j].append(i)
    iso=np.zeros(len(states)); ddbl=np.zeros(len(states)); inc=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        occ=[((up>>i)&1)+((dn>>i)&1) for i in range(L)]
        defect=[o!=1 for o in occ]
        for i in range(L):
            if occ[i]==2:
                ndef=sum(defect[j] for j in neigh[i])
                inc[n]+=ndef
                if ndef==0:
                    iso[n]+=1
        for i,j in bonds:
            if occ[i]==2 and occ[j]==2:
                ddbl[n]+=1
    e,v=gs(K,Dv,U,k=1)
    w=v[:,0]**2
    D=float(w@Dv); nd=float(w@Ndd); I=float(w@iso); DD=float(w@ddbl); C=float(w@inc)
    print(f'{bc}{L} U={U} D={D:.5f} Ndd={nd:.5f} isoD={I:.5f} ddbl={DD:.5f} inc={C:.5f} (iso+ddbl)/D={(I+DD)/D:.5f} Ndd-(D-I-DD)={nd-(D-I-DD):.5f}')

for L,bc in [(4,'O'),(6,'O'),(6,'P'),(8,'P'),(10,'O')]:
    for U in [0,2,4,8]:
        run(L,bc,U)
