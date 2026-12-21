"""Package and compare the native and NumPy final square states on retained chains."""
from features import *
from evaluator import make_square,log_patch
def export(sizes):
    table={};files={}
    for n in sizes:
        tag='softbare%d_30'%n
        for i,source in enumerate(('q','alt')):
            key=source+str(n)+'_30'
            z=result(source+tag)
            rec=z[-1] if i else z
            p=rec['params']
            assert len(p)==95
            table[key]=dict(n=n,rs=30,base=p[:41],patch=p[41:64],residual=p[64:])
            files[key]=('alt2' if i else 'q')+tag
    (out.parent/'square.json').write_text(json.dumps({'square':table},indent=1))
    ans={}
    for key,z in table.items():
        f=make_square(key);n=z['n']
        y=bank(files[key])[:,::128].reshape(-1,7+2*n)
        X=y[:,7:].reshape(-1,n,2)*z['rs']
        a=np.array([f(x) for x in X])
        assert np.all(y[:,1]==a[:,0])
        err=max(abs(a[:,1]-y[:,0]));assert err<1e-7
        c=X[0].copy();c[[0,1]]=c[[1,0]]
        c[0,0]+=np.sqrt(n*np.pi)*30
        assert f(c)[0]==-a[0,0] and abs(f(c)[1]-a[0,1])<1e-7
        compress=[[s,max(f(x*s)[1]-v[1] for x,v in zip(X,a))] for s in [.45,.65,.85]]
        ans[key]=dict(log=err,count=len(X),compression=compress)
        print(key,ans[key],flush=True)
    dump('export',ans)
if __name__=='__main__':export([int(x) for x in sys.argv[1:]] or [74,114])
