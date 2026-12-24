import sys,ctypes,numpy as np,pbf,fast,hubbf as H
st,d=pbf.load(sys.argv[1]); R=fast.Resp(st,(.4,),1); L=st.geo.L
for b,n in ((0,1),(2,3)):
    o=[]
    for l in ('./libfast_ref.so','./libprev.so','./libnew.so'):
        q=d['x'][:16].copy(); r=H.seeds(16,3); _,e,lg,i=R.run(d['coef'],float(d['c0']),q,r,burn=b,ns=n,thin=n-1,lib_=ctypes.CDLL(l)); o.append((e[-1],lg[-1],q))
    for k in (1,2): same=(o[0][2]==o[k][2]).all(1); print('burn',b,'prev' if k==1 else 'new','same chains',same.sum(),'of 16; there dE/L',abs(o[0][0]-o[k][0])[same].max()/L,'dlog',abs(o[0][1]-o[k][1])[same].max())
