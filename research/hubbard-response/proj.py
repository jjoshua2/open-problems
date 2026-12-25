"""energy of the state summed over its translations, from samples of the state itself: E = sum_T <psi|H T psi> / sum_T <psi|T psi>. proj.py state.npz per_chain seed"""
import sys,numpy as np,pbf,fast,hubbf as H,time
st,d=pbf.load(sys.argv[1]); g=st.geo; L=g.L; R=fast.Resp(st,(.4,),1); c,c0=d['coef'],float(d['c0']); x=d['x'][np.arange(128)%len(d['x'])].copy(); r=H.seeds(128,int(sys.argv[3])); R.run(c,c0,x,r,burn=30,eloc=False); X=R.run(c,c0,x,r,ns=int(sys.argv[2]),thin=3,eloc=False)[0].reshape(-1,L)
def ev(X):
    y=np.ascontiguousarray(X).copy(); n=len(y); o=R.run(c,c0,y,H.seeds(n,1),ns=1,thin=0); f=np.empty((n,R.P),np.float32); l=o[2][0]; e=o[1][0]; return l,e
co=c.ravel(); import loc; LR=loc.Resp(st,(.4,),1)
def sign(X): f=LR.feat(X,h=False)[0].astype(float)@c; return st.evaluate(X,eloc=False)[2]*np.sign(c0+f)
lx,ly=g.lx,g.ly; xs,ys=g.lat.x,g.lat.y
def shift(X,a,b): # site (x,y) -> (x+a,y+b), with the sign of reordering
    m=((xs+a)%lx)*ly+(ys+b)%ly; Y=np.zeros_like(X); Y[:,m]=X; s=np.ones(len(X))
    for t in (1,2):
        for q in range(len(X)):
            p=m[np.flatnonzero(X[q]&t)]; k=len(p); s[q]*=(-1)**int((np.triu(p[:,None]>p[None,:],1)).sum()%2)
    return Y,s
l0,e0=ev(X); s0=sign(X); num=[];den=[]; n=len(X)
for a in (0,):
    for b in range(0,ly//2 if a==0 else ly//2):
        Y,p=shift(X,a,b); l,e=ev(Y); rr=np.exp(l-l0)*sign(Y)*s0*p; num.append(rr*e/L); den.append(rr); print(a,b,'overlap %.4f +- %.4f'%(rr.mean(),rr.std()/n**.5),'E of the pair %.5f'%((rr*e).mean()/rr.mean()/L),'max |r| %.1f'%abs(rr).max(),flush=True)
num=np.array(num);den=np.array(den)
def res(sel,w=None): N=(num[sel]).sum(0); D=(den[sel]).sum(0); E=N.mean()/D.mean(); return E,((N-E*D)/D.mean()-(num[0]-num[0].mean())).std()/n**.5
print("single",num[0].mean(),num[0].std()/n**.5); print("sum over translations",res(list(range(len(num)))),"gain",res(list(range(len(num))))[0]-num[0].mean())
