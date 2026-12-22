"""Score-compensated angular scalar beyond both matching pair columns on independent chains."""
from bankprep import *
from scipy.optimize import minimize_scalar
names=['P1','P15','P2','P3','P4','G15']
def test(tag):
    a=get(tag);z=np.load(cache/('scalar'+tag+'.npz'))
    F,Q,W,E=[z[k] for k in ('F','Q','w','E')]
    ch,n=W.shape;nt=ch//2;N=len(F);i0=N//2;B=F.shape[1]-18
    W=W.ravel();E=E.ravel();old=np.r_[a.t[:-4],np.zeros(18)]
    U=F@old+a.offset;Y,H,J=gate2(U,0)
    q=Q@old;norm=q@old
    tr=np.arange(i0)
    def params(ii):
        w=W[ii]/W[ii].sum();h=H[ii];l=J[ii];f=F[ii];c=w@f;f=f-c
        G=np.einsum('i,ijk->jk',w*h*h,Q[ii])
        X=f.T@((w*h*l)[:,None]*q[ii])
        G+=X+X.T+f.T@((w*l**2*norm[ii])[:,None]*f)
        b=f.T@((E[ii]-w@E[ii])*h*w)
        return c,G,b
    c,G,b=params(tr)
    f=F-c
    def raw(p,ii=slice(i0,None)):
        v,d,_=gate2(U[ii]+f[ii]@p,0);delta=d-H[ii]
        k=delta**2*norm[ii]+2*delta*d*(q[ii]@p)+d*d*((Q[ii]@p)@p)
        w=W[ii]*np.exp(2*(v-Y[ii]));e=E[ii]+k
        a=lambda x:leave(x.reshape(nt,n))
        return a(w*e)/a(w),w.mean()**2/(w@w/len(w))
    def profile(G,b,cols,ridge=.012):
        M=G+ridge*np.diag(G.diagonal());ix=np.arange(B)
        P=np.eye(len(b))[:,cols];P[:B]=-np.linalg.solve(M[:B,:B],M[np.ix_(ix,cols)])
        A=P.T@M@P;d=P.T@b
        return -P@np.linalg.solve(A,d)
    def single(j,G=G,b=b,ridge=.012):
        cols=np.arange(B+3*j,B+3*j+3);i=cols[-1]
        pairs=profile(G,b,cols[:2],ridge);both=profile(G,b,cols,ridge)
        return pairs,both,both[i],(both-pairs)/both[i]
    ref=raw(b*0)[0]
    alpha=-1/32;out={}
    for j,key in enumerate(names):
        v,d,t,P=single(j)
        ep,_=raw(v);ea,ess=raw(d);v0,_=raw(P*alpha);e1,_=raw(P*t)
        out[key]=dict(t=t,pairs=err(ref-ep),full=err(ref-ea),extra=err(ep-ea),one=err(ref-e1),common=err(ref-v0),
                      ess=ess,score=P@b,curv=P@G@P,step=d,offset=-c@d)
        print(tag,key,np.round([t,*out[key]['extra'],*out[key]['full'],*out[key]['common'],ess],5),flush=True)
    # Two basis functions with every matching pair term included.
    both={}
    for j in [1,5]:
        cols=np.r_[B+6:B+9,B+3*j:B+3*j+3]
        first=profile(G,b,cols[:-1]);full=profile(G,b,cols)
        both[names[j]]=dict(total=err(ref-raw(full)[0]),extra=err(raw(first)[0]-raw(full)[0]))
    # Estimate curvature of the original gated log tilt and the stationary point
    # on the kinetic projection direction. Use only training chains to select its scale.
    _,_,t,P=single(2);v=f@P;A=H*v
    def path(ii):
        w=W[ii]/W[ii].sum();e=E[ii]-w@E[ii]
        a=A[ii]-w@A[ii];x=v[ii]
        dr=q[ii]@P;rr=(Q[ii]@P)@P
        b=w@(e*a)
        k=w@(H[ii]**2*rr+2*H[ii]*J[ii]*x*dr+(J[ii]*x)**2*norm[ii])
        cov=w@(e*a*a);ext=2*cov+w@(e*J[ii]*x*x)
        def L(t):
            u,d,_=gate2(U[ii]+t*x,0)
            p=d-H[ii];g=t*d
            W1=w*np.exp(2*(u-Y[ii]))
            return W1@(e+p*p*norm[ii]+2*p*g*dr+g*g*rr)/W1.sum()
        opt=minimize_scalar(L,method='bounded',bounds=(-.12,.05),options={'xatol':1.e-9})
        h=1.e-5
        assert abs((L(h)-L(-h))/(4*h)-b)<1.e-4
        assert abs((L(h)+L(-h)-2*L(0))/(2*h*h)-(k+ext))<.2
        return dict(b=b,k=k,ext=ext,linear=-b/k,hessian=-b/(k+ext),minimum=opt.x,
                    atCommon=L(alpha),slope=w@H[ii],rmsSlope=np.sqrt(w@(H[ii]**2)),std=np.sqrt(w@((U[ii]-w@U[ii])**2)))
    T=path(tr);test=path(slice(i0,None))
    jj=[]
    for i in range(nt):
        ix=tr[tr//n!=i];cc,g,h=params(ix);jj.append(single(2,g,h)[2])
    se=np.std(jj)*np.sqrt(nt-1)
    check={str(l):single(2,ridge=l)[2] for l in [0.,.0001,.001,.012,.05]}
    print('audit',tag,T,test,se,check,flush=True)
    files.save('scalar'+tag,dict(fd=float(z['fd']),match=float(z['diff']),chain=[ch,n],models=out,combo=both,ridge=check,se=se,
        train=T,test=test,commonMinusSelected=err(raw(P*T['minimum'])[0]-raw(P*alpha)[0]),selected=err(ref-raw(P*T['minimum'])[0])))
if __name__=='__main__':
    for tag in sys.argv[1:]:test(tag)
