"""Search + prove with the author's code at small L, keep results here (certificates/ is untouched)."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'../..')
import os,time,pickle,certify,solve,proof
import numpy as np
L=int(sys.argv[1]); scale=float(sys.argv[2])
os.makedirs('out',exist_ok=True)
for v in sys.argv[3:]:
    t=time.time(); P=certify.problem('square',L,v,log=lambda *a,**k:None); S=solve.Solver(P)
    w=None
    for i,(rho,st) in enumerate(certify.COLD):
        if i: S.change(rho); w=S.w
        S.rho=rho; S.run(int(st*scale),memory=20,every=10**9,w=w,log=lambda *a,**k:None)
    f=f"out/{certify.name('square',L,v)}.npz"
    certify.pack(f,*S.polish(*S.result(),int(100*scale)))
    Z,lam=certify.unpack(f,P); _,Z,lam=S.repair(Z,lam)
    b,p=proof.prove(P,Z,lam)
    pickle.dump(dict(Z=Z,lam=lam,bound=b,parts=p),open(f[:-4]+'.pkl','wb'))
    print(L,v,'full',repr(b),'printed %.9f'%b,'OVERSTATED' if float('%.9f'%b)>b else 'ok',{k:float('%.3g'%x) for k,x in p.items()},round(time.time()-t),'s',flush=True)
