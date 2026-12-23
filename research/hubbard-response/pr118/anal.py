import sys,numpy as np,scipy.linalg as sl,sbf
fs=sys.argv[1:]; F=np.concatenate([np.load(f)['F'] for f in fs]); H=np.concatenate([np.load(f)['H'] for f in fs]); nb,nc=F.shape[:2]; F=F.reshape(-1,44); H=H.reshape(-1,44); c0=sbf.load118().c0
b=F[:,0]+F[:,22]; F=F/b[:,None]; H=H/b[:,None]; n=len(F); ch=np.tile(np.arange(nc),nb); G=16
def en(c,ii=slice(None)): p=F[ii]@c; return (p*(H[ii]@c)).mean()/(p*p).mean()/96
def jk(cs):                                  # energies and jackknife over groups of chains (also of the differences to the first)
    g=ch%G; full=np.array([en(c) for c in cs]); j=np.array([[en(c,g!=k) for c in cs] for k in range(G)]); d=j-j[:,:1]; return full,np.sqrt((G-1)*j.var(0)),full-full[0],np.sqrt((G-1)*d.var(0))
def fit(idx,ii=slice(None),reg=1e-3):
    A=F[ii][:,idx]; B=H[ii][:,idx]; sc=np.sqrt((A*A).mean(0)); A=A/sc; B=B/sc; S=A.T@A/len(A); h=A.T@B/len(A); h=(h+h.T)/2; S[np.diag_indices(len(S))]+=reg*np.r_[0,np.ones(len(S)-1)]; e,v=sl.eigh(h,S); c=np.zeros(44); c[idx]=v[:,0]/sc; return c
def cross(idx):                              # fit on half of the chains, evaluate on the other half
    h=ch%2; r=[en(fit(idx,h==k),h!=k) for k in (0,1)]; return np.mean(r)
z=lambda **k: None
one=np.zeros(44); one[[0,22]]=1; A=np.zeros(44); A[0]=1; full=np.tile(np.r_[c0,np.ones(21)],2); fa=np.r_[full[:22],np.zeros(22)]
p=F@full; w=p*p; print('n',n,'ESS of full',w.sum()**2/(w*w).sum()/n,'single',(F[:,0]**2).sum()**2/(F[:,0]**4).sum()/n)
V=dict(sum_only=one,single_only=A,full118=full,single_with_118_response=fa)
sym=np.eye(22); 
def sub(ids,both=True):                      # tied coefficients across the branches: fit in the folded space
    return ids
Fs,Hs=F.copy(),H.copy()
def tied(ids,ii=slice(None),both=True,reg=1e-3):
    T=np.zeros((44,len(ids))); 
    for k,i in enumerate(ids): T[i,k]=1; T[22+i,k]=1 if both else 0
    A=F[ii]@T; m=(A*A[:,:1]).mean(0)/(A[:,0]**2).mean(); m[0]=0; T=T-np.outer(T[:,0],m); A=F[ii]@T; B=H[ii]@T; sc=np.sqrt((A*A).mean(0)); A/=sc; B/=sc; S=A.T@A/len(A); h=A.T@B/len(A); h=(h+h.T)/2; S[np.diag_indices(len(S))]+=reg*np.r_[0,np.ones(len(S)-1)]; e,v=sl.eigh(h,S); return T@(v[:,0]/sc*np.sign(v[0,0]))
def cv(ids,both=True): g=ch%4; return np.mean([en(tied(ids,g!=k,both),g==k) for k in range(4)])
allc=list(range(22)); 
for nm,ids in dict(refit_all=allc,tangent=[0,1],twobody=[0]+list(range(2,22)),onsite_filter_off=[0]+list(range(2,12)),filtered=[0]+list(range(12,22)),exchange=[0,3,13],same=[0,4,14],pair=[0,2,12],exch_pair_same=[0,2,3,4,12,13,14]).items():
    for both in (True,False): V[nm+('' if both else '_single')]=tied(ids,both=both); V[nm+('' if both else '_single')+'.cv']=cv(ids,both)
names=[k for k in V if not k.endswith('.cv')]; e,s,d,sd=jk([V[k] for k in names])
for k,a,b_,c,q in zip(names,e,s,d,sd): print(f"{k:28s} {a:.5f}({b_*1e5:.0f})  minus sum_only {c:+.5f}({q*1e5:.0f})", f"cv {V[k+'.cv']:.5f}" if k+'.cv' in V else '')
