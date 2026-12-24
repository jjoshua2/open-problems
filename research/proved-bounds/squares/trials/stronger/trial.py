"""One trial: python3 trial.py NAME J2 L 'python expression giving dict of options' -> polished floor, saved to runs/NAME.npz"""
import build,sys,time,os,resource,pickle
import relax,solve,certify,build
import numpy as np
from build import *
def main(name,J2,L,opts,plan=((3e-2,250),(1e-2,400),(3e-3,600),(1e-3,1000)),polish=300,warm=None,text=''):
    t0=time.time()
    P=(build.custom if 'spec' in opts else build.problem)(L,J2,log=lambda *a,**k:None,**opts); shown=text; P.changed='after' in opts; full=len(P.keys)
    if 'spec' in opts: build.reduce(P,log=lambda *a:None)
    S=solve.Solver(P); t1=time.time()
    print(name,shown,"moments",full,len(P.keys),"eqs",P.B.shape[0],"blocks",[b.n for b in P.blocks],"setup %.0fs"%(t1-t0),flush=True)
    w=None
    if warm:
        w=build.embed(P,S,pickle.load(open("runs/%s.pkl"%warm,"rb")),plan[0][0])
    n=0
    for i,(rho,steps) in enumerate(plan):
        if i: S.change(rho); w=S.w
        S.rho=rho; S.run(steps,memory=20,every=steps,w=w); n+=steps
    t2=time.time()
    y=S.y.copy(); build.save("runs/%s.pkl"%name,P,S)
    ub=solve.floor(P,*S.result())[1][0]
    Z,lam=S.polish(*S.result(),polish)
    low=S.repair(Z,lam)[0]
    proved=float('nan'); prim=P.c@y; sizes=(full,len(P.keys),P.B.shape[0])
    if getattr(P,'big',None) and not P.changed:      # the same matrices in the original, unreduced problem, with all rounding bounded
        import proof
        _,Z,lam=S.repair(Z,lam)
        if P.combine is not None: lam=P.combine.T@lam
        build.restore(P); proved,parts=proof.prove(P,Z,lam); print('proof',name,proved,parts,flush=True)
    line="%s\tJ2=%s L=%d\t%s\tmoments %d>%d\teqs %d\tblocks %s\tfloor %.6f\tproved %.6f\tdual %.6f\tprimal %.6f\t%.3f s/step\tsetup %.0fs\ttotal %.0fs\t%.2f GB"%(name,J2,L,shown,*sizes,[b.n for b in P.blocks],low,proved,ub,prim,(t2-t1)/n,t1-t0,time.time()-t0,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
    print(line,flush=True); open("runs/log.tsv","a").write(line+"\n")
if __name__=="__main__":
    kw=eval(sys.argv[5]) if len(sys.argv)>5 else {}
    main(sys.argv[1],sys.argv[2],int(sys.argv[3]),eval(sys.argv[4]),text=sys.argv[4],**kw)
