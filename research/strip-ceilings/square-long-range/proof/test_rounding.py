"""strings computed with 24-bit arithmetic against 53 bits, and the error bound for 24 bits: python test_rounding.py run.py"""
import sys,importlib.util,itertools,numpy as np
sp=importlib.util.spec_from_file_location('prog',sys.argv[1]); P=importlib.util.module_from_spec(sp); sp.loader.exec_module(P)
st,cps,g=P.read(); worst=0.; cases=[([(x,0) for x in range(4)],[(x,0) for x in range(4)]),([(0,0),(1,0),(2,0),(3,0),(1,1)],[(x,0) for x in range(4)]),([(0,0),(1,0)],[(0,0),(1,0),(1,1)]),([],[(0,1),(1,1)])]
good=[[P.Edge(st,cps[k],k).table(o,f)[0] for o,f in cases] for k in 'tb']
st.B={k:[([(o,i,m.astype(np.float32),t.astype(np.float32)) for o,i,m,t in b],full) for b,full in v] for k,v in st.B.items()}; st.R=st.R.astype(np.float32); st.buf=[b.astype(np.float32) for b in st.buf]; P.DT=np.float32; P.U=2.**-24; st.local=1.01*(2*st.dmax+70)*st.dmax*P.U; st.Rerr=4*st.dmax*P.U
for k,G in zip('tb',good):
    for (o,f),A in zip(cases,G):
        F,err=P.Edge(st,cps[k],k).table(o,f); d=np.sqrt(((F-A)**2).sum((1,2))).max(); worst=max(worst,d/err); print(k,len(o),'open spins',len(f),'flips: largest error %.1e, bound %.1e'%(d,err),flush=True)
print('largest ratio %.1e'%worst); assert worst<1
