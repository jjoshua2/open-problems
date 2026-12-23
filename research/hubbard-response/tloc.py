import numpy as np,pbf,resp,loc,time,hubbf as H
st,d=pbf.load('r1_avg.npz'); A=resp.Resp(st,(.4,)); R=loc.Resp(st,(.4,)); x=d['x'][:16].copy(); print(R.shells,R.ncl,R.P)
t=time.time(); f,fh,e2,l2=R.feat(x); print('s/sample/core',(time.time()-t)/16*4); g,gh,e,l=A.feat(x[:4]); print('E',abs(e-e2[:4]).max())
f_=f.reshape(16,R.ncl,R.nsh,128).sum(1); g=g.reshape(4,36,70); gh=gh.reshape(4,36,70); h_=fh.reshape(16,R.ncl,R.nsh,128).sum(1)
for k,(a,b) in enumerate(R.shells): print((a,b),abs(f_[:4,k,:70]-g[:,9*a+b]).max(),abs(h_[:4,k,:70]-gh[:,9*a+b]).max()/abs(gh).max())
# the hop and pair-hop contractions against exact insertion of the operator (second-quantised brute force through determinants of minors)
L,N=96,84; s=x[0]; import itertools
G=None
def dense():
    M=np.zeros((N,2*L)); k=0; gg=st.geo
    for t in (0,1):
        for i in range(L):
            if s[i]>>t&1:
                for dd in range(gg.KB):
                    j=gg.nbB[i,dd]; D0=np.exp(st.h0[t,j,s[j]]+sum(st.h[t,j,a,s[j],s[gg.nb[j,a]]] for a in range(gg.K))); Xx=st.e0[t,j,s[j]]+sum(st.e[t,j,a,s[j],s[gg.nb[j,a]]] for a in range(gg.K)); v=st.B[t,i,dd,int(s[i]==3),s[j]]*D0; M[k,t*L+j]+=v; M[k,(1-t)*L+j]+=v*Xx
                k+=1
    b,g=np.kron(np.eye(2),R.b[0]),np.kron(np.eye(2),R.g[0]); return b@st.Phi[0]@np.linalg.inv(M@st.Phi[0])@M@g
G=dense(); W=lambda a,b,d,c: G[c,a]*G[d,b]-G[d,a]*G[c,b]     # <c+_a c+_b c_d c_c>
tot=np.zeros((R.nsh,4))
for i in range(L):
    for q,j in enumerate(R.nbS[i]):
        if i==j: continue
        sh=R.shS[0,q]
        for a in (0,1): b=1-a; tot[sh,0]+=G[a*L+j,a*L+i]; tot[sh,1]+=W(a*L+i,b*L+i,b*L+i,a*L+j); tot[sh,2]+=W(a*L+i,b*L+j,b*L+j,a*L+j)
        tot[sh,3]+=W(i,L+i,L+j,j)
z=f_[0]; print('hop, hop n_i, hop n_j, pair hop',abs(np.stack([z[:,70:86].sum(1),z[:,86:102].sum(1),z[:,102:118].sum(1),z[:,118:].sum(1)],1)-tot).max(),abs(tot).max())
c=np.random.default_rng(0).normal(size=R.P)*1e-3; rn=H.seeds(16,1); oc,oe,ol,info=R.run(c,1.0,x.copy(),rn,burn=0,ns=1,thin=0); a=1+f@c; h=e2+fh@c; print('E full two ways',abs(oe[0]-h/a).max(),abs(ol[0]-l2-np.log(abs(a))).max())
t=time.time(); R.run(c,1.0,x.copy(),rn,burn=0,ns=1,thin=0); print('E of the full state, s/sample/core',(time.time()-t)/16*4)
