"""clump.py PR...: does a state hide weight in crowded configurations? The verifier's compression gate moves ordinary samples by a few
fixed maps; here chains start with one tight cluster of m electrons in an ordinary configuration, or with the whole cell squeezed, and run
with a cycle of small steps. A cluster that stays is weighed against the ordinary chains: B = 2 (log|psi| - ordinary mean) + log of the
volume it has (m electrons in a ball of its size, any m of the N). B > 0 means the cluster region outweighs the ordinary one."""
import sys,os,time,json;sys.path.insert(0,'/home/claude/q04/k')
import numpy as np;from math import lgamma,pi,log
from par import kernel;from cell import cell
T=float(os.environ.get('SEC','60'))
def run(a,seed=1):
    info,inst,p,k=kernel(a);dim=int(inst['model'][3]);n=k.nc//dim;q=inst['params'];nu=int(q['N_up']);rs=float(q['rs']);A=np.asarray(cell(inst),float);Ai=np.linalg.inv(A);V=abs(np.linalg.det(A));g=np.random.default_rng(seed)
    adv=lambda x,la,step,nm:k.run(x,la,step,g.normal(size=(nm,len(x),k.nc)),np.log(g.random((nm,len(x)))),A)
    # ordinary chains: from uniform random positions, step tuned
    nc=24;x=(g.random((nc,n,dim))@A).reshape(nc,-1);la=k.logpsi(x)[1];st=.05*rs;t0=time.time();nb=0
    import glob,pickle;ck=sorted(glob.glob(f'/home/claude/q04/out/{a}/k_*.json.ck'))
    if ck: x=np.asarray(pickle.load(open(ck[0],'rb'))[1]['x'])[:nc];la=k.logpsi(x)[1]     # chains of a full run
    else:
        while (time.time()-t0<T/3 or nb<max(2000,20*n)) and nb<6000: x,la,ac=adv(x,la,st,20);st*=np.exp(ac.mean()-.5);nb+=20
    o=la.copy();mu,sd=o.mean(),o.std();X=x.reshape(nc,n,dim)
    # crowded starts
    t0=time.time();k.logpsi(x);tl=(time.time()-t0)/nc;slow=tl*100*2000>240
    ms=[m for m in ((5,8,11,14,17,22,30,45) if slow else (3,5,8,11,14,17,22,30,45,60)) if m<=max(.6*n,8)];S=[];L=[];M=[]
    for m in ms:
        for w in (.05,.12,.25):                          # rms radius of the cluster over rs; the electrons nearest to a point, so that the rest stays ordinary
            for r in range(1 if slow else 4):
                y=X[g.integers(nc)].copy();ce=g.random(dim)@A;d=y-ce;d=d-np.round(d@Ai)@A;o_=np.argsort((d**2).sum(1))
                ix=np.r_[o_[o_<nu][:(m+1)//2],o_[o_>=nu][:m//2]] if n>nu and (r%2 or slow) else o_[:m]
                e=d[ix]-d[ix].mean(0);y[ix]=ce+e/np.sqrt((e**2).sum(1).mean())*w*rs;S.append(y.ravel());L.append((m,w));h=np.zeros((n,dim));h[ix]=1;M.append(h.ravel())
    for c in (.2,.35,.5,.7):
        for r in range(1 if slow else 3): S.append((((X[g.integers(nc)]@Ai)%1.-.5)*c@A+A.sum(0)/2).ravel());L.append((n,-c));M.append(np.ones(k.nc))
    M=np.array(M);cadv=lambda x,la,step,nm:k.run(x,la,step,g.normal(size=(nm,len(x),k.nc))*M,np.log(g.random((nm,len(x)))),A)
    z=np.array(S);lz=k.logpsi(z)[1];z0=lz.copy();bad=~np.isfinite(lz);best=lz.copy();t0=time.time();nm=0;steps=np.array([.0007,.002,.006,.015,.03,.06])*rs
    keep=~bad;z,lz=z[keep],lz[keep];L=[l for l,b in zip(L,keep) if b];M=M[keep];best=best[keep]
    while (time.time()-t0<T or nm<1500) and nm<20000:
        for s in steps:                                  # the cluster alone, then everything
            z,lz,_=cadv(z,lz,s,7);best=np.maximum(best,lz);z,lz,_=adv(z,lz,s,3);best=np.maximum(best,lz)
        nm+=60
    # clusters left: the largest group within .5 rs of one electron
    def cl(y):
        d=y[:,None]-y[None];d=d-np.round(d@Ai)@A;r=np.sqrt((d**2).sum(-1));h=(r<.5*rs).sum(1);i=h.argmax();return h[i],r[i]
    lim=max(cl(y)[0] for y in X)+1;rows=[]
    for y,l,b,(m0,f) in zip(z.reshape(len(z),n,dim),lz,best,L):
        h,r=cl(y);m=int(h);R=max(np.sort(r)[m-1],1e-3*rs);ball=(pi*R**2 if dim==2 else 4/3*pi*R**3)
        B=2*(l-mu)+(m-1)*log(min(1,ball/V))+lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1)+log(m);rows.append((B if m>lim else -np.inf,m,round(R/rs,3),round(float(l),1),m0,f))
    left=[r for r in rows if r[1]>lim];top=max(rows,key=lambda r:r[0]);hi=max(rows,key=lambda r:r[3]);tl_=sorted([r for r in rows if r[1]>lim],key=lambda r:-r[3])[:4]
    res=dict(pr=int(a),inst=info['instance'],ordinary=[round(float(mu),1),round(float(sd),1)],from_run=bool(ck),starts=len(rows),nonfinite=int(bad.sum()),left=len(left),worst_B=None if not left else round(float(top[0]),1),worst=top[1:] if left else None,heaviest=[r[1:] for r in tl_],max_logpsi=hi[3],max_at=hi[1:],start_max=round(float(np.nanmax(z0[np.isfinite(z0)])),1),moves=nm)
    res['verdict']='FAIL' if (left and (top[0]>0 or tl_[0][3]>mu+6*sd)) else 'trapped, negligible' if left else 'clear'
    return res
for a in sys.argv[1:]:
    r=run(a);print(json.dumps(r,default=float),flush=True);open('/home/claude/q04/clump.jsonl','a').write(json.dumps(r,default=float)+'\n')
