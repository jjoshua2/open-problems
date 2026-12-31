import sys; sys.path.insert(0,'/home/user/kag'); sys.argv=['x','4','96','1','o']
from su2k import *; import cert, importlib.util
sp=importlib.util.spec_from_file_location('r','/home/user/kag/fin/run.py'); R=importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
lat=Kagome(4); net=Net(lat,circuit('hb',4)); net.compile(torch.float64); S,F,th=pickle.load(open('X160h.pkl','rb'))
ch=cert.Channel(S.AL); P=S.u1.__self__; S.AL=ch.A; S.dt=np.float64
for y in range(24): S.C[y]={k:m.astype(np.float64) for k,m in S.C[y].items()}
st=St(S.u1(),np.float64,1e-13); O=net.densities(st)
print('largest entry difference between the two density codes',max(float(np.abs(ch.density(k)[0]-O[k].numpy()).max()) for k in O))
G=[g.numpy() for g in net.gates(th)]; print('old code %.10f'%net.total(st,O,net.gates(th)))
L=R.Lattice(); pl,co=R.networks(L,R.circuit()); print('run.py  ',R.certified_upper(S.AL,G,pl,co,lambda *a:0))
print('same plain bonds',sorted((p%24,q-p//24*24) for _,p,q in net.plain)==sorted(pl))
# gates of run.py against the fitted ones
_,F2,t2=pickle.load(open('X160k.pkl','rb')); G2=net.gates(t2); print('gates',max(np.abs(R.exponential(sum(w*(R.permutation(p)-R.permutation(p).T) for w,p in g))-h.numpy()).max() for g,h in zip(R.GATES,G2)))
