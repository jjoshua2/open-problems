import os; ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.path.insert(0,ROOT+'/check')
from joint2d import *
import replay2d
def tojson(eps,P,x,f): save2(f,eps,P,x)
def polish(rs2,verbose=True,tmax=8):
    f=OUT+'rs%g.json'%rs2; c=json.load(open(f)); P=P2(c['eps'],c['a'],c['b'],c['c'],c['d'],ng=900); x=np.concatenate([c['p'],c['o'],c['l'],np.maximum(c['t'],1e-10),[np.log(c['tau']),c['pw']]])
    x[:P.na]/=x[:P.na].sum(); i=P.ix
    w=None
    for so in (1,.9999,.999,.99):
        z=x.copy(); z[i[1]:i[2]]*=so
        for sc in (.9999,.999,.99,.95,.9,.7,.4):
            y=z.copy(); y[i[2]:i[4]]*=sc; y[i[3]:i[4]]=np.maximum(y[i[3]:i[4]],1e-10); q=P.cons(y)
            if q is not None and q.min()>0: w=P.solve(y,t0=1e6,t1=1e8,tmax=tmax); break
        if w is not None: break
    if w is None: print(rs2,"no start for polishing",q.min(),q.argmin(),len(P.r),len(P.q),flush=True); return
    for d in (1e-4,3e-4,1e-3,3e-3,1e-2):
        z=w.copy(); z[i[2]:i[4]]*=1-d; z[i[1]:i[2]]*=1-d/3; g='/tmp/_c2.json'; tojson(c['eps'],P,z,g); r=replay2d.check(replay2d.load(g),verbose=False)
        if r[0]: tojson(c['eps'],P,z,'/tmp/ok2d_rs%g.json'%rs2); print(rs2,"J %.6f cl %.5f G %.4f"%P.value(z),"shrink",d,"%.0fs"%(time.time()-T0),flush=True); return
    print(rs2,"strict check fails:"); replay2d.check(replay2d.load(g))
if __name__=="__main__":
    for r in sys.argv[1:]: polish(float(r))
