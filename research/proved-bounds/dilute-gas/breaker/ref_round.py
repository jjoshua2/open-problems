"""Referee program 8: rounding allowance of ref_radial.py: |float sum - 40 digit sum| / sum|terms| for D, L, K (and T) at random r, every certificate; must stay far below 5e-13."""
import sys,glob,math
import numpy as np, mpmath as mp
sys.path.insert(0,"/home/user/open-problems/research/proved-bounds/dilute-gas/breaker")
import ref_radial as R
D="/home/user/open-problems/research/proved-bounds/dilute-gas/"; rng=np.random.default_rng(3); worst=[0,0,0]
for f in glob.glob(D+"certs*/rs*.json"):
    c=R.load(f); h=mp.mpf(2 if "l" in c else 3)/2; a,b,p,o=c["a"],c["b"],c["p"],c["o"]
    DC,DX=R.merge(*R.prod(p,a,p,a)); KC,KX=R.merge(*R.prod(o,b,o,b)); KC=[k*(x/mp.pi)**h for k,x in zip(KC,KX)]; LC,LX=R.prod(p,a,o,b)
    r=np.concatenate([np.geomspace(2e-3,.3,6),rng.uniform(.3,11,10)]); z=np.zeros_like(r)
    v,_,_,s=R.csum(R.F(DC),R.F(DX),r,r,r); worst[0]=max(worst[0],max(abs(float(mp.mpf(x)-mp.fsum(k*mp.erfc(mp.sqrt(y)*mp.mpf(q))/mp.mpf(q) for k,y in zip(DC,DX))))/t for x,t,q in zip(v,s,r)))
    for n,(C,X) in enumerate(((KC,KX),(LC,LX))): v,_,_,s=R.gsum(R.F(C),R.F(X),r,r,r); worst[n+1]=max(worst[n+1],max(abs(float(mp.mpf(x)-mp.fsum(k*mp.exp(-y*mp.mpf(q)**2) for k,y in zip(C,X))))/t for x,t,q in zip(v,s,r)))
print("worst relative rounding (D, K, L):",worst)
