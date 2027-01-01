import numpy as np
exec(open('rdm.py').read().split('for L,bc,U in')[0])
M = 0.5*np.diag(delta) - Hp
ev,W=np.linalg.eigh(M)
labs=[lab[a]+lab[b] for a,b in states2]
for k in range(16):
    vec=W[:,k]
    desc=', '.join(f'{labs[q]}:{vec[q]:+.3f}' for q in range(16) if abs(vec[q])>0.08)
    print(round(float(ev[k]),3), desc)
