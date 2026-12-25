import os,sys,hashlib
from pathlib import Path
p=Path('qmbl_pyrochlore_even_frozen').resolve()
os.environ['LOCAL_MATS']=str(p/'localF_mats.npz')
os.environ['LOCAL_BASIS']=str(p/'localF_basis_gram.npz')
os.environ['GRAPH']=str(p/'graphS321.json')
sys.path.insert(0,str(p))
from parity_mps import *
names=['qmbl_pyrochlore_refine/pyroG3213x2_chi40_s1.npz','qmbl_pyrochlore_even_transfer/control3x2_chi40_s0.npz','qmbl_pyrochlore_even_transfer/evenF3x2_s0.npz']
assert hashlib.sha256(Path(names[0]).read_bytes()).hexdigest()=='51581cc31cc2a6b8d408146780ffd0d993b43d8703510564f5fb39d7d292e0b0'
prior=[(-1.462490683804723,-1.462595209587747,.9911399732424901),(-1.4625487730375069,-1.462664128282644,.9898117669292208),(-1.4619418477586796,-1.4629489079642837,.8909897603388561)]
coords,W=mpo(3,2);N=len(coords)
for filename,ref in zip(names,prior):
    with np.load(filename)as z:
        assert z['coords'].tolist()==coords
        aa=[z[f'A{k}']for k in range(N)];qq=[z[f'q{k}']for k in range(N+1)]
        assert [len(q) for q in qq]==[1,32]+[40]*21+[32,1]
        assert np.max(abs(z['L']-L))<1e-10 and np.array_equal(z['mz'],mz)
        E=np.ones((1,1,1));C=E.copy();norm=np.ones((1,1));nc=norm.copy()
        for k in range(N-1,-1,-1):
            a=aa[k];b=flipA(a)
            E=re(E,a,a,W[k]);C=re(C,a,b,W[k])
            norm=rnorm(norm,a,a);nc=rnorm(nc,a,b)
        ans=(E.item()/norm.item()/(12*N),(E.item()+C.item())/(norm.item()+nc.item())/(12*N),nc.item()/norm.item())
        assert np.max(abs(np.array(ans)-ref))<1e-8
        print(filename,ans,flush=True)
print('REVERSED MATCHED NUMERIC CONTROLS PASS (not exact)')
