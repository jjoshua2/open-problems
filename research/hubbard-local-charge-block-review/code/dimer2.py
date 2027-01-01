import numpy as np
# states listed by occupations
# 0 (2,2) both down? occ 2 is down, 1 is up, 3 double, 0 empty
states=[(2,2),(3,0),(1,2),(2,1),(0,3),(1,1)]
# Use explicit construction with hopping amplitude -1
L=2
basis=[]
for up in range(4):
    for dn in range(4):
        if bin(up).count('1')+bin(dn).count('1')==2:
            basis.append((up,dn))
idx={s:i for i,s in enumerate(basis)}
N=len(basis)
K=np.zeros((N,N))
D=np.zeros(N)
for n,(up,dn) in enumerate(basis):
    D[n]=bin(up&dn).count('1')
    for spin_occ, spin in ((up,0),(dn,1)):
        for a,b in ((0,1),(1,0)):
            if (spin_occ>>a)&1 and not (spin_occ>>b)&1:
                new=spin_occ ^ (1<<a) ^ (1<<b)
                t=(new,dn) if spin==0 else (up,new)
                K[idx[t],n] += -1.0
print('basis', basis)
print(K)
print('D', D)
for U in [0,2,4,8]:
    H=K+np.diag(U*D)
    ev=np.linalg.eigvalsh(H)
    c=(np.sqrt(U*U+16)-U)/4
    print('U',U,'E0',ev[0],'per site',ev[0]/2,'-c',-c)
