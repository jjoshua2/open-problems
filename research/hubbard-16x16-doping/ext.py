"""Neighbour data of samples of psi0 (c0 + c.f): ext.py state.npz chains samples burn seed out.npz"""
import sys, os, time, ctypes, numpy as np, ppf, prf, hubbf as H
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),"libext.so")); P=H.P
def neighbours(st,R,C,c0,X,most=None):
    X=np.ascontiguousarray(X,np.int8); n=len(X); most=most or 4*st.N; q0=np.zeros(n); lp=np.zeros(n); cnt=np.zeros(n,np.int32); A=np.zeros((n,most)); Q=np.zeros((n,most)); p=st.b.pars(); C=np.ascontiguousarray(C,np.float64)
    bad=lib.neighbours(ctypes.byref(p),P(st.F),ctypes.byref(R.p),P(C),ctypes.c_double(c0),ctypes.c_int(n),P(X),ctypes.c_int(most),P(q0),P(lp),P(cnt),P(A),P(Q)); assert not bad,bad; m=cnt.max(); return q0,lp,cnt,A[:,:m],Q[:,:m]
if __name__=="__main__":
    s,d=ppf.load(sys.argv[1]); nc,ns,burn,seed=map(int,sys.argv[2:6]); R=prf.Resp(s); C,c0=d["coef"],float(d["c0"]); L=s.geo.L; r=H.seeds(nc,seed); t=time.time()
    x=d["x"][np.arange(nc)%len(d["x"])].astype(np.int8).copy(); R.run(C,c0,x,r,burn=burn,ns=0,eloc=False); print("burn",round(time.time()-t),flush=True); O=[]; E=[]; D=[]
    for k in range(ns):
        _,oe,_,_=R.run(C,c0,x,r,burn=3,ns=1,eloc=True); q0,lp,cnt,A,Q=neighbours(s,R,C,c0,x); D.append(s.U*(x==3).sum(1)); O.append((q0,np.pad(A,((0,0),(0,4*s.N-A.shape[1]))),np.pad(Q,((0,0),(0,4*s.N-Q.shape[1]))))); e=D[-1]-(A*Q).sum(1)/q0
        E.append(e); print(k,round(time.time()-t),e.mean()/L,abs(e-oe[0]).max(),np.mean(E)/L,flush=True)
    np.savez(sys.argv[6],q0=np.concatenate([o[0] for o in O]),R=np.concatenate([o[1] for o in O]).astype(np.float32),Q=np.concatenate([o[2] for o in O]).astype(np.float32),D=np.concatenate(D),E=np.concatenate(E),ch=np.tile(np.arange(nc),ns),L=L)
