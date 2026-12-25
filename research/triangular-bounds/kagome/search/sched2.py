"""schedule from the stored start: python sched2.py x16.pkl start.pkl PLAN32 PLAN64 [fast]"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import kfl2 as K, numpy as np, pickle, math, time
if 'fast' in sys.argv:          # compiled two-sided steps for tests; the rest unchanged
    import fast as FA; K.Paths.both=FA.both
I,T,beta,step,A0,err=pickle.load(open(sys.argv[1],'rb')); L=None; STARTS=[[K.SITES[i] for i in r] for r in ((0,1,2,3,4,5,6,7,12,13,14,15),(0,1,2,3,4,5,8,9,10,11,12,13))]
if sys.argv[2]!='none':
    Q=pickle.load(open(sys.argv[2],'rb'))[3]; A={S:[a+sum(b) for a,*b in zip(A0[S],*(K.on_cluster(R,x,S) for R,x in zip(STARTS,Q)))] for S in A0}; K.say('start')
def run(A0,T,L,steps,dt,start=None,clip=1e-6):
    A0={S:[a.astype(dt) for a in b] for S,b in A0.items()}; last=None
    if start: ev,z=K.density({S:[a.astype(dt) for a in b] for S,b in start.items()},1e-9); ln=K.log_of(ev,clip); L={q:(V*ln[q].astype(dt))@V.T for q,(_,V) in ev.items()}; K.say('start, value %.6f'%(-T*z))
    L={q:x.astype(dt) for q,x in L.items()}
    for k,(st,mo) in enumerate(steps):
        A={S:[a.copy() for a in b] for S,b in A0.items()}; K.lift(L,A,dt); ev,z=K.density(A,1e-9 if dt==np.float32 else 1e-13); ln=K.log_of(ev,clip); new={q:(V*ln[q].astype(dt))@V.T-L[q] for q,(_,V) in ev.items()}
        gap=max(float(np.linalg.eigvalsh(x.astype(np.float32))[-1]) for x in new.values()); L,last={q:L[q]+dt(st)*new[q]+(dt(mo)*(L[q]-last[q]) if last and mo else 0) for q in L},L; K.say('round',k+1,dt.__name__,(st,mo),'value %.6f'%(-T*z),'gap %.4f'%gap,'-> %.6f'%(-T*(z+gap)))
    return L
L=run(A0,T,None,eval(sys.argv[3]),np.float32,A); L=run(A0,T,L,eval(sys.argv[4]),np.float64)
ev={q:np.linalg.eigh(x) for q,x in L.items()}; print('CERTIFIED',K.certify(A0,err,T,{q:w for q,(w,_) in ev.items()},{q:V for q,(_,V) in ev.items()}))
