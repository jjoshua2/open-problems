from gauge import *

def main():
 t=time.time();p0,c,q=coefficients();basep=p0/q;rng=np.random.default_rng(273);B={};v0={};cache={};active=[6,7,8,9,10]
 def setup(ne):
  if ne not in B:
   B[ne]=[x.astype(float) for x in build(ne)];v0[ne]=rng.standard_normal(B[ne][0].shape[0]);print('built',ne,flush=True)
 def ev(ne,x):
  setup(ne);b=B[ne];p=np.r_[basep,x[:-1]];M=sum(v*a for v,a in zip(p,b) if v!=0)
  if M.shape[0]==1:e=M[0,0];z=np.ones(1)
  else:
   E,V=eigsh(M,k=1,which='SA',tol=1e-9,ncv=24,maxiter=10000,v0=v0[ne]);e=E[0];z=V[:,0]
  return e,np.array([z@(a@z) for a in b[8:]])
 def all_ev(x):
  key=(tuple(x[:-1]),tuple(active));
  if cache.get('key')==key:return cache['r']
  E,D=zip(*(ev(ne,x) for ne in active));r=np.array(E),np.array(D);cache.update(key=key,r=r);return r
 def objective(x):return -x[-1]/6
 jac=np.r_[np.zeros(11),-1/6]
 x=np.r_[np.zeros(11),c/q];print('initial',objective(x),all_ev(x)[0],flush=True)
 for r in range(2):
  cons=[dict(type='ineq',fun=lambda x:all_ev(x)[0]-x[-1],jac=lambda x:np.c_[all_ev(x)[1],-np.ones(len(active))])]
  def cb(x):
   if cb.i%5==0:print('iter',cb.i,objective(x),min(all_ev(x)[0]-x[-1]),list(x),time.time()-t,flush=True)
   cb.i+=1
  cb.i=0
  res=minimize(objective,x,jac=lambda x:jac,method='SLSQP',bounds=[(-2,2)]*11+[(None,None)],constraints=cons,callback=cb,options={'maxiter':80,'ftol':1e-9});x=res.x
  vals=[]
  for ne in range(19):
   e=ev(ne,x)[0];vals.append(float(e));print('sector',ne,e-x[-1],flush=True)
   if ne not in active:del B[ne];del v0[ne]
  xx=x.copy();xx[-1]=min(vals)-.005;bound=(xx[-1]+.875*(4*basep[5]+4*basep[6]+basep[7]))/6
  print('BOUND',bound,res.message,list(xx),flush=True);Path(f'fixed{r}.json').write_text(json.dumps(dict(p=np.r_[basep,xx].tolist(),bound=bound,vals=vals)))
  viol=[ne for ne,e in enumerate(vals) if e<x[-1]-1e-6 and ne not in active]
  if not viol:break
  active=sorted(set(active)|set(viol));x[-1]=min(vals)-.001
if __name__=='__main__':main()
