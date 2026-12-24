"""linear response fit on the features of feats.py, judged on held-out chains"""
import sys,glob,re,numpy as np,resp
NT=70; NC=[7,7,7,7,10,6,10,10,6]; O=np.r_[0,np.cumsum(NC)]; NAMES='oo zz xx yy ox oz n x z'.split(); L=96
def load(pat,kmax=None):
    fs=sorted(glob.glob(pat+'_[0-9]*.npz'),key=lambda s:int(re.findall(r'_(\d+)\.npz',s)[0]))[:kmax]; ds=[np.load(f) for f in fs]; F=np.concatenate([d['f'] for d in ds]); H=np.concatenate([d['fh'] for d in ds]); e=np.concatenate([d['e'] for d in ds]); ch=np.concatenate([np.arange(len(d['e']))%128 for d in ds]); return F,H,e,ch
def shells(lx=6,ly=16): m=ly//2+1; return np.array([sum(divmod(k,m)) for k in range((lx//2+1)*m)])
def groups(nf,full=2,chans=range(9),filt=None,const=99,odd=True):
    """label per raw feature: full tables up to distance `full`, one number per channel up to `const`, dropped beyond"""
    sd=shells(); lab=-np.ones((nf,len(sd),NT),int); n=0
    for F in (range(nf) if filt is None else filt):
        for s,d in enumerate(sd):
            for c in chans:
                if d<=full: lab[F,s,O[c]:O[c+1]]=np.arange(NC[c])+n; n+=NC[c]
                elif d<=const and NAMES[c] not in ('oz','z','n','x'): lab[F,s,O[c]:O[c+1]]=n; n+=1
    return lab.ravel(),n
def reduce(A,lab,n):
    k=lab>=0; o=np.argsort(lab[k],kind='stable'); A=A[:,k][:,o]; l=lab[k][o]; st=np.r_[0,np.flatnonzero(np.diff(l))+1]; return np.add.reduceat(A,st,axis=1).astype(np.float64)
def solve(F,H,e,regs,tol=1e-7,it=2):
    n=len(e); mu=F.mean(0); A=F-mu; B=H-np.outer(e,mu); sd=A.std(0); keep=sd>1e-5; sd=np.where(keep,sd,1); A=A/sd*keep; B=B/sd*keep; S=A.T@A/n; h=A.T@B/n; E=e.mean(); g=A.T@(e-E)/n; r=[]
    for w in regs:
        c=-np.linalg.solve(h-E*S+w*np.diag(np.where(keep,1.0,1.0))+w*0.0*S,g); r.append(c/sd*keep)
    return mu,r
def energy(F,H,e,mu,c): a=1+F@c-mu@c; b=e+H@c-e*(mu@c); return (a*b).sum(),(a*a).sum(),(a**4).sum()
def cv(F,H,e,ch,regs,k=4):
    r=np.zeros((k,len(regs),3)); 
    for j in range(k):
        t=ch%k==j; mu,cs=solve(F[~t],H[~t],e[~t],regs)
        for i,c in enumerate(cs): r[j,i]=energy(F[t],H[t],e[t],mu,c)
    E=r[:,:,0].sum(0)/r[:,:,1].sum(0)/L; base=e.mean()/L; d=np.array([[r[j,i,0]/r[j,i,1]/L-e[ch%k==j].mean()/L for i in range(len(regs))] for j in range(k)]); ess=r[:,:,1].sum(0)**2/r[:,:,2].sum(0)/len(e); return E-base,d.std(0,ddof=1)/np.sqrt(k),ess
if __name__=='__main__':
    F,H,e,ch=load(sys.argv[1]); nf=F.shape[1]//(NT*36); print('n',len(e),'E0',e.mean()/L,'var/L',e.var()/L,'nf',nf); regs=[.1,.3,1,3,10]
    for spec in sys.argv[2:]:                    # e.g. full=1,const=1,filt=[0,1]
        nm=spec; lab,n=groups(nf,**eval(f'dict({spec})'))
        A,B=reduce(F,lab,n),reduce(H,lab,n); E,s,w=cv(A,B,e,ch,regs); print(f'{nm:16s} K {n:5d} held-out gain per site '+' '.join(f'{r}:{a*1e5:+.0f}({b*1e5:.0f},ess{x:.2f})' for r,a,b,x in zip(regs,E,s,w)),flush=True)
