import numpy as np
from scan import build, gs, popcount

def states_of(L):
    ups=[u for u in range(1<<L) if popcount(u)==L//2]
    dns=[d for d in range(1<<L) if popcount(d)==L//2]
    return [(u,d) for u in ups for d in dns]

def run(L,bc,U):
    Dv,Ndd,ends,K=build(L,bc,L//2,L//2)
    states=states_of(L)
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    neigh=[[] for _ in range(L)]
    for i,j in bonds:
        neigh[i].append(j); neigh[j].append(i)
    iso=np.zeros(len(states)); A2=np.zeros(len(states)); ddbl=np.zeros(len(states)); hh=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        occ=[((up>>i)&1)+((dn>>i)&1) for i in range(L)]
        defect=[o!=1 for o in occ]
        for i in range(L):
            if occ[i]==2:
                ndef=sum(defect[j] for j in neigh[i])
                if ndef==0: iso[n]+=1
                if ndef==2: A2[n]+=1
        for i,j in bonds:
            if occ[i]==2 and occ[j]==2: ddbl[n]+=1
            if occ[i]==0 and occ[j]==0: hh[n]+=1
    e,v=gs(K,Dv,U,k=1)
    w=v[:,0]**2
    D=float(w@Dv)
    print(f'{bc}{L} U={U} D={D:.5f} Ndd={float(w@Ndd):.5f} isoD={float(w@iso):.5f} A2={float(w@A2):.5f} D-iso+A2={D-float(w@iso)+float(w@A2):.5f} ddbl={float(w@ddbl):.5f} hh={float(w@hh):.5f} iso/D={float(w@iso)/D:.5f}')

for L,bc in [(4,'O'),(4,'P'),(6,'O'),(6,'P'),(8,'O'),(8,'P')]:
    for U in [0,4]:
        run(L,bc,U)
