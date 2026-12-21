from screen import *
from scipy.linalg import eigh
from shell import moments
so=ct.CDLL('./order/libshell.so')
so.shell.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_void_p,ct.c_void_p]
so.shell.restype=None
def compute(g,x):
    X=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    z=np.empty((len(X),2,X.shape[1]+1))
    so.shell(g.d,g.n,len(X),g.L,X.ctypes.data,z.ctypes.data)
    return z
def evaluate(tag):
    if tag.startswith('panel') or tag in ['hold74_30','direct74']:
        z=np.load(cache/('four'+tag+'.npz'))
        e=z['e'];q=z['q'][:,:2,:2];c=z['c'][:,:2];f=z['f'][:,:2];err={}
    else:
        if tag=='fresh26' or tag=='checkQ':
            g=start('26_30' if tag=='fresh26' else '14_30')[0]
            z=np.load(cache/(tag+'.npz'))
            x=z['x'];e=z['e'].reshape(x.shape[:2])
        else:
            g,_,_,x,e,_=bank(tag)
            x=x[:,::2];e=e[:,::2]
        first=x[0,0]
        p=compute(g,first)[0]
        err0=max(abs(moments(np,first.reshape(g.n,g.d),g.L,g.d==3)-p[:,0]))
        dx=1.e-5*np.eye(len(first))
        err1=abs((compute(g,first+dx)[:,:,0]-compute(g,first-dx)[:,:,0]).T/2.e-5-p[:,1:]).max()
        assert err0<1.e-8 and err1<1.e-5,(err0,err1)
        err=dict(value=err0,grad=err1)
        a=compute(g,x)
        f=a[:,:,0];G=a[:,:,1:];q=(5e5/g.n/g.r**2)*(G@G.transpose(0,2,1));c=np.zeros_like(f)
    h=e.shape;e=e.ravel()
    m=len(e)//2;mu=f[:m].mean(0);f=f-mu
    v=np.column_stack([np.ones(m),f[:m]])
    y=np.column_stack([np.zeros(m),c[:m]])
    H=(v.T*(e[:m]-e[:m].mean()))@v+v.T@y+y.T@v
    H[1:,1:]+=q[:m].sum(0)
    S=v.T@v
    def model(M):
        J=np.zeros((len(M)+1,3));J[0,0]=1;J[1:,1:]=M
        d,V=eigh(J@H@J.T,J@S@J.T)
        return (V[1:,0]@M/V[0,0]),-d[0]
    def tab(w,a):return np.stack([w,a],1).reshape(h[0]//2,h[1],2)
    ref=tab(np.ones(m),e[m:]);ans={};tabs={}
    gram=q[:m].mean(0)
    beta=-gram[0,1]/gram[0,0]
    for key,M in dict(radial=[[1.,0.]],one=[[0.,1.]],tie=[[1/6,1.]],orth=[[beta,1.]],both=np.eye(2),fixed=[[-.0015,-.009]]).items():
        w,pred=model(np.array(M))
        if key=='fixed':w=np.array(M[0]);pred=None
        a=f[m:]@w;b=c[m:]@w;d=np.einsum('i,bij,j->b',w,q[m:],w)
        W=1+2*a+2*a*a
        T=tab(W,W*e[m:]+2*(1+2*a)*b+d*(1+2*a)**2/W)
        tabs[key]=T
        ans[key]=dict(gain=pair(ref,T),pred=pred,ess=W.mean()**2/(W*W).mean(),weights=w.tolist())
    ans['both_over_radial']=pair(tabs['radial'],tabs['both'])
    ans['both_over_tie']=pair(tabs['tie'],tabs['both'])
    print(tag,round(beta,4),[(k,np.round(v['gain'],3)) for k,v in ans.items() if type(v)==dict],flush=True)
    (dest/('resp'+tag+'.json')).write_text(json.dumps(dict(err=err,mu=mu.tolist(),beta=beta,fit=ans),indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:evaluate(item)
