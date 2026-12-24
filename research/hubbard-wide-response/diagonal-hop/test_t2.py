"""local energies with a diagonal hop against a sum over amplitudes from the from-scratch engine: T2=-0.2 python test_t2.py state.npz (a state with coef)"""
import sys,numpy as np,pbf,loc,fast,hubbf as H
st,d=pbf.load(sys.argv[1]); g=st.geo; L=g.L; n=3; r=H.seeds(n,3); x=H.random_conf(g.lat,n,*st.N,3); R=fast.Resp(st,(.4,),1); Q=loc.Resp(st,(.4,),1); c,c0=d['coef'],float(d['c0']); R.run(c,c0,x,r,burn=10,eloc=False); nb=H.Lattice(g.lx,g.ly,8).nb; t=[1,1,1,1]+[pbf.T2]*4
def full(z): e,l,s,*_=st.evaluate(z,eloc=False); a=c0+Q.feat(z,h=False)[0].astype(float)@c; return l,s,a
_,oe,_,_=R.run(c,c0,x.copy(),r,ns=1,thin=0); e1=st.evaluate(x)[0]; f,h,e2=R.feat(x)
for k in range(n):
    Y=[x[k]]; w=[0.]
    for i in range(L):
        for b in range(8):
            j=nb[i,b]
            for bit in (1,2):
                if x[k,i]&bit and not x[k,j]&bit: y=x[k].copy(); y[i]^=bit; y[j]^=bit; Y.append(y); w.append(t[b])
    l,s,a=full(np.array(Y)); w=np.array(w); r0=s*s[0]*np.exp(l-l[0]); U=st.U*(x[k]==3).sum()
    # the sign in evaluate is for electrons ordered by site and spin, so a hop carries the parity of the electrons it passes
    p=np.ones(len(Y)); 
    for q in range(1,len(Y)): i,j=np.flatnonzero(Y[q]!=x[k]); bit=Y[q][i]^x[k][i]; p[q]=(-1)**int(((x[k][i+1:j]&bit)>0).sum())
    print('anchor',U-(w*r0*p).sum(),e1[k],e2[k],'with response',U-(w*r0*p*a/a[0]).sum(),oe[0,k])
