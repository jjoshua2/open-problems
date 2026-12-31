"""The same exact tests for Hubbard and t-J cells.  python small_fermions.py"""
from small_cells import *
import warnings; warnings.filterwarnings("ignore")
def hopterm(st,n,bonds,t,sgn=1):  # single-spin hopping matrix on masks (sorted)
    R=[];C=[];V=[]
    for i,j,s in bonds:
        for a,b in((i,j),(j,i)):
            f=np.nonzero(((st>>b)&1)&(1-((st>>a)&1)))[0]; m=st[f]; lo,hi=min(a,b),max(a,b); mask=((1<<hi)-1)^((1<<(lo+1))-1); par=np.array([bin(x).count("1")&1 for x in (m&mask)]); R.append(np.searchsorted(st,m^(1<<a)^(1<<b)));C.append(f);V.append(-t*s*(1.-2*par))
    return sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),(len(st),)*2)
def hub(L,M,nu,nd,U):
    n=L*M; b=[(i,j,1.) for i,j,_ in sq(L,M)]; su,sd=np.sort(combos(n,nu)),np.sort(combos(n,nd)); H=sp.kron(hopterm(su,n,b,1),sp.eye(len(sd)))+sp.kron(sp.eye(len(su)),hopterm(sd,n,b,1)); D=np.array([[bin(a&c).count("1") for c in sd] for a in su]).ravel()*U; return su,sd,(H+sp.diags(D)).tocsr(),D/U,b
def hubhost(L,M,nu,nd,U,g,m,pert=.05,seed=0):
    n=L*M; su,sd,H,D,b=hub(L,M,nu,nd,U); r=np.random.default_rng(seed); h=np.zeros((n,n))
    for i,j,_ in b: h[i,j]=h[j,i]=-1+pert*r.standard_normal()
    st=np.array([(-1)**(i//M+i%M) for i in range(n)]); pu=orb(h+m*np.diag(st),nu); pd=orb(h-m*np.diag(st),nd); return H,np.kron(dets(pu,su,n),dets(pd,sd,n))*np.exp(-g*D)
for(L,M,nu,nd,U)in((3,3,3,3,4),(3,3,4,4,8),(4,3,3,3,8)):
    b=None
    for g in(.3,.6,.9,1.2):
        for m in(0,.5,1.):
            H,p=hubhost(L,M,nu,nd,U,g,m); p/=np.linalg.norm(p); e=p@(H@p); b=min(b or (9e9,),(e,g,m))
    H,p=hubhost(L,M,nu,nd,U,*b[1:]); forms(f"Hubbard {L}x{M} {nu}+{nd} U={U} g,m={b[1:]}",H,p,L*M,cs=(.5,1,1.5,2,4,8,32),two=False)
def tj(L,M,nu,nd,J,g=0.):
    n=L*M; b=[(i,j,1.) for i,j,_ in sq(L,M)]; su,sd=np.sort(combos(n,nu)),np.sort(combos(n,nd)); ok=np.array([(a&sd)==0 for a in su]).ravel(); k=np.nonzero(ok)[0]; T=(sp.kron(hopterm(su,n,b,1),sp.eye(len(sd)))+sp.kron(sp.eye(len(su)),hopterm(sd,n,b,1))).tocsr()[k][:,k]
    # J (S.S - nn/4) : built from second-quantised pair hop: S+iS-j = c+iu cid c+jd cju
    a=su[k//len(sd)]; d=sd[k%len(sd)]; pos=-np.ones(len(su)*len(sd),int); pos[k]=np.arange(len(k)); D=np.zeros(len(k)); R=[];C=[];V=[]
    cnt=lambda x,i:np.array([bin(v).count("1")&1 for v in x&((1<<i)-1)])
    for i,j,_ in b:
        ui,uj,di,dj=[(x>>y)&1 for x,y in((a,i),(a,j),(d,i),(d,j))]; D-=J/2*((ui&dj)|(uj&di))
        for p,q in((i,j),(j,i)): # up at q, down at p -> up at p, down at q : c+pu c qu (hop up q->p) times -(c+qd c pd)
            f=np.nonzero(((a>>q)&1)&((d>>p)&1))[0]; a2=a[f]^(1<<p)^(1<<q); d2=d[f]^(1<<p)^(1<<q); lo,hi=min(p,q),max(p,q); mk=((1<<hi)-1)^((1<<(lo+1))-1); s1=np.array([bin(v).count("1")&1 for v in a[f]&mk]); s2=np.array([bin(v).count("1")&1 for v in d[f]&mk]); R.append(pos[np.searchsorted(su,a2)*len(sd)+np.searchsorted(sd,d2)]);C.append(f);V.append(-J/2*(1.-2*((s1+s2)&1)))
    H=T+sp.diags(D)+sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),T.shape); r=np.random.default_rng(1); h=np.zeros((n,n))
    for i,j,_ in b: h[i,j]=h[j,i]=-1+.05*r.standard_normal()
    pu=orb(h,nu); pd=orb(h,nd); return H.tocsr(),np.kron(dets(pu,su,n),dets(pd,sd,n))[k]
for(L,M,nu,nd,J)in((3,3,3,3,.4),(3,3,4,4,.4),(4,3,4,4,.4)): H,p=tj(L,M,nu,nd,J); print("herm",abs(H-H.T).max()); forms(f"t-J {L}x{M} {nu}+{nd} J={J}",H,p,L*M,cs=(.5,1,1.5,2,4,8,32),two=False)
