"""are the very large log|psi| seen from crowded starts real? re-evaluate those configurations from scratch"""
import sys,numpy as np
src=open('starts2.py').read().split("for nm,f in dict(")[0]; exec(src)
for nm,f in (('holes',clump),('spins',ferro),('block',doublons)):
    x=np.stack([f() for _ in range(n)]); r=H.seeds(n,77); oc,_,ol,i=R.run(c,c0,x,r,ns=25,thin=1,eloc=False); X=oc.reshape(-1,L); ol=ol.ravel(); _,_,l2,_=R.run(c,c0,X.copy(),H.seeds(len(X),1),ns=1,thin=0,eloc=False); l2=l2[0]
    print(nm,'running value: max',ol.max().round(1),'from scratch: max',l2.max().round(1),'| largest disagreement',abs(ol-l2).max().round(1),'share off by >1',(abs(ol-l2)>1).mean().round(3),'drift',i[1])
