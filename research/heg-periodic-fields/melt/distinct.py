"""Split a Fourier triangle exactly by the number of distinct particle labels."""
import sys
sys.path.insert(0,'cycles')
from triangle import *
from scipy.linalg import eigh
def basis(g,x):
    f,names=features(g,x)
    import ast
    q=np.array([a for a in grok.product(range(-2,3),repeat=g.d) if a>(0,)*g.d and np.dot(a,a)<=4])
    p=[];lookup={}
    for s in [0,1]:
        signs=np.where((np.arange(g.n)<g.u)|(s==0),1.,-1.)
        for l in np.unique((q*q).sum(1)):
            lookup[s,l]=len(p)
            A=q[(q*q).sum(1)==l]*2*np.pi/g.L
            z=signs[None,:,None]*np.exp(1j*(x.reshape(-1,g.n,g.d)@A.T))
            r=z.sum(1)
            d=-2*(z*r[:,None,:].conj()).imag@A/len(A)
            p.append(np.column_stack([(abs(r)**2).mean(1)-g.n,d.reshape(len(x),-1)]))
    p=np.stack(p,1);D=np.zeros((len(names),len(lookup)))
    for j,name in enumerate(names):
        for t,l in enumerate(ast.literal_eval(name[3:])):
            D[j,lookup[int(t!=0 and name.startswith('css')),l]]+=1
    z=f.copy();z[:,:,0]-=g.n
    z-=D@p
    return np.concatenate([p,z],1),D,names

def run(item):
    g,v,c=start(item.split('-')[0])
    z=np.load(cache/('walk'+item+'.npz'))
    x=z['x'][:,::2];e=z['e'].reshape(32,1280)[:,::2]
    X=x.reshape(-1,g.n*g.d)
    K=5e5/g.n/g.r**2
    F=[];Q=[]
    for b in chunks(X,128):
        f,D,names=basis(g,b)
        F.append(f[:,:,0].copy())
        G=f[:,:,1:]
        Q.append(K*(G@G.transpose(0,2,1)))
    F=np.vstack(F);Q=np.vstack(Q)
    m=len(X)//2;u=F[:m].mean(0);F-=u
    U=np.column_stack([np.ones(m),F[:m]])
    H=(U.T*(e[:16].ravel()-e[:16].mean()))@U
    H[1:,1:]+=Q[:m].sum(0)
    S=U.T@U
    r,p=D.shape;I=np.eye(1+p+r)
    models=dict(pairs=I[:p+1],distinct=np.vstack([I[0],I[p+1:]]),raw=np.vstack([I[0],I[p+1:]+D@I[1:p+1]]),joint=I)
    def tab(w,a):return np.stack([w,a],1).reshape(16,-1,2)
    E=e[16:].ravel()
    ref=tab(np.ones(m),E);res={};tabs={}
    for name,M in models.items():
        d,V=eigh(M@H@M.T,M@S@M.T)
        t=V[:,0]@M
        w=t[1:]/t[0]
        y=F[m:]@w
        q=np.einsum('i,bij,j->b',w,Q[m:],w)
        a=1+2*y+2*y*y
        T=tab(a,a*E+q*(1+2*y)**2/a)
        tabs[name]=T
        res[name]=dict(pred=-d[0],gain=pair(ref,T),ess=a.mean()**2/(a*a).mean(),w=w.tolist())
    res['joint_over_pairs']=pair(tabs['pairs'],tabs['joint'])
    res['joint_over_raw']=pair(tabs['raw'],tabs['joint'])
    print(item,[(k,np.round(t['gain'] if isinstance(t,dict) else t,3)) for k,t in res.items()],flush=True)
    Path('melt/data/distinct'+item+'.json').write_text(json.dumps(dict(models=res,mu=u.tolist(),names=names,D=D.tolist()),indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
