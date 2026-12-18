from theory import *
from scipy.optimize import minimize
def compact(g):
 return [11*j+i for j in range(4) for i in ([0,5] if g.u==g.n else [0,1,5,6,7])]
def learn(g,y):
 ids=compact(g);f=[];Q=[];e=y[:,:,5].flatten();e-=e.mean()
 for a in chunks(y):
    z=features(g,a[:,7:])[:,ids]
    f.append(z[:,:,0].copy())
    Q.append(z[:,:,1:]@z[:,:,1:].transpose(0,2,1)*(5e5/g.n/g.r**2))
 f=np.vstack(f);mu=f.mean(0);f-=mu;Q=np.vstack(Q)
 K=Q.mean(0);R=.001*np.diag(np.diag(K))
 U=np.linalg.inv(np.linalg.cholesky(K+R).T)
 def obj(a):
    c=U@a;t=np.tanh(f@c);p=1-t*t
    kc=(Q@c);q=kc@c;w=np.exp(2*t);w/=w.sum()
    E=e+p*p*q;avg=w@E
    grad=f.T@(w*2*p*(E-avg-2*t*p*q))+2*kc.T@(w*p*p)
    return avg+c@R@c,U.T@(grad+2*R@c)
 res=minimize(obj,np.zeros(len(ids)),jac=True,method='BFGS',tol=2e-6,options={'maxiter':80})
 assert np.max(abs(res.jac))<.0002
 c=np.zeros(55);c[ids]=U@res.x
 return np.r_[c,-mu@c[ids]],res.fun
if __name__=='__main__':
 for item in sys.argv[1:]:
    g=Gas(*map(int,item.split('_')));t=time.time()
    m,loss=learn(g,bank(g,21000))
    np.save('model/'+item,m)
    print(item,round(time.time()-t,1),round(loss,2),m[compact(g)].round(3),round(m[-1],4),flush=True)
