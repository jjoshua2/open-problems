import os; ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import joint2d,pol2d
from pol2d import *
import io,contextlib,shutil
CERT=ROOT+'/certs2d/'; os.makedirs('/tmp/cand',exist_ok=True); pol2d.OUT='/tmp/cand/'; rng=np.random.default_rng(int(sys.argv[1])); TM=float(sys.argv[2]); T1=time.time()
RS=(75,50,30,40,20,75,50,30,20); best={r:json.load(open(CERT+'rs%g.json'%r))['J'] for r in set(RS)}; k=0
while time.time()-T1<TM:
    r=RS[k%len(RS)]; k+=1; eps=round(round(r**-.5,6)-1e-6,6); sc=rng.uniform(1.05,1.2); tau=rng.uniform(.8,1.); pw=rng.uniform(2.75,3.4); src=rng.choice(['20','30','40','60'])
    with contextlib.redirect_stdout(io.StringIO()):
        try:
            P,x=initial(eps,src,sc,tau,pw); w=None if x is None else fit(eps,x,P,10**rng.uniform(5.2,6),1e7,6)
        except Exception as e: w=None
    if w is None: continue
    J=P.value(w)[0]
    if J<best[r]+4e-4: continue
    save2('/tmp/cand/rs%g.json'%r,eps,P,w); f='/tmp/ok2d_rs%g.json'%r
    if os.path.exists(f): os.remove(f)
    with contextlib.redirect_stdout(io.StringIO()):
        try: pol2d.polish(float(r),tmax=6)
        except Exception as e: pass
    if os.path.exists(f):
        J2=json.load(open(f))['J']
        if J2>best[r]+1e-4: best[r]=J2; shutil.copy(f,CERT+'rs%g.json'%r); print(r,"J %.6f (coarse %.6f) src %s scale %.3f tau %.2f p %.2f %.0fs"%(J2,J,src,sc,tau,pw,time.time()-T1),flush=True)
        else: print("   ",r,J,J2,flush=True)
print("end",best)
