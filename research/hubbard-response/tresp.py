import numpy as np,pbf,resp,time,hubbf as H,itertools
st,d=pbf.load('r1_avg.npz'); R=resp.Resp(st); x=d['x'][:32].copy(); e,l,sg,_,_=st.evaluate(x)
t=time.time(); f,fh,e2,l2=R.feat(x); dt=time.time()-t; print('P',R.P,'E',abs(e-e2).max(),'log',np.ptp(l-l2), 's/sample/core',dt/32*4)
# brute-force check of the contractions: insert exp(eps O_i) exp(eps O'_j) into the determinant and differentiate
L=96; N=84; s=x[0]; X=R.p; g=st.geo; import ctypes
def rows(s):
    M=np.zeros((N,2*L)); k=0
    for t in (0,1):
        for i in range(L):
            if s[i]>>t&1:
                for dd in range(g.KB):
                    j=g.nbB[i,dd]; D0=np.exp(st.h0[t,j,s[j]]+sum(st.h[t,j,a,s[j],s[g.nb[j,a]]] for a in range(g.K))); Xx=st.e0[t,j,s[j]]+sum(st.e[t,j,a,s[j],s[g.nb[j,a]]] for a in range(g.K)); v=st.B[t,i,dd,int(s[i]==3),s[j]]*D0; M[k,t*L+j]+=v; M[k,(1-t)*L+j]+=v*Xx
                k+=1
    return M
A=rows(s); Phi=st.Phi[0]; pa=dict(o=np.eye(2),z=np.diag([1.,-1]),x=np.array([[0,1.],[1,0]]),y=np.array([[0,-1j],[1j,0]]))
def two(F,a,i,b,j):                 # normal ordered <(c+Pc)_i (c+Qc)_j> by Wick from an independent dense G
    G=np.kron(np.eye(2),R.b[F])@Phi@np.linalg.inv(A@Phi)@A@np.kron(np.eye(2),R.g[F]); ix=[i,L+i]; jx=[j,L+j]; Pm,Qm=pa[a],pa[b]; return np.trace(Pm@G[np.ix_(ix,ix)])*np.trace(Qm@G[np.ix_(jx,jx)])-np.trace(Pm@G[np.ix_(ix,jx)]@Qm@G[np.ix_(jx,ix)])
# the Wick formula itself at tau = 0: second-order insertion of commuting-order c+c+cc through the matrix determinant lemma
def ins(a,i,b,j):
    e=1e-4; r=0; W0=np.linalg.slogdet(A@Phi)
    def z(u,v): O=np.eye(2*L,dtype=complex); O2=O.copy(); O[np.ix_([i,L+i],[i,L+i])]+=u*pa[a]; O2[np.ix_([j,L+j],[j,L+j])]+=v*pa[b]; q=np.linalg.slogdet(A@O@O2@Phi); return q[0]*np.exp(q[1]-W0[1])/W0[0]
    return (z(e,e)-z(e,-e)-z(-e,e)+z(-e,-e))/(4*e*e)
print('Wick vs insertion (i != j)',[complex(two(0,a,3,b,20)-ins(a,3,b,20)).__abs__().__round__(6) for a,b in ('oo','zz','xx','yy','ox','oz')])
sh=R.shell; O=[0,7,14,21]; e=R.eta
for F in (0,1):
    for c,(a,b) in enumerate(('oo','zz','xx','yy')):
        k=resp.NT*23; tot=f[0].reshape(2,R.nsh,70)[F,23,O[c]:O[c]+7].sum(); br=sum(two(F,a,i,b,j)*(e[i]*e[j] if a in 'xy' else 1) for i,j in zip(*np.where(sh==23))); print(F,a+b,tot,np.round(br,5))
c=np.random.default_rng(0).normal(size=R.P)*1e-3*np.tile(np.r_[np.ones(28),np.ones(42)*0.3],2*R.nsh); rn=H.seeds(32,1); 
oc,oe,ol,info=R.run(c,1.0,x.copy(),rn,burn=0,ns=1,thin=0); a=1+f@c; h=e2+fh@c; print('E full two ways',abs(oe[0]-h/a).max(),abs(ol[0]-l2-np.log(abs(a))).max())
