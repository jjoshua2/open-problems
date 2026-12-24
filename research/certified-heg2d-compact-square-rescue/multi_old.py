"""Shared finite grid/coupled κ traversal, physically 2D old CAR witness."""
from old_car import *
import time
def run_multi(N,stretch,lamlist,gaussianlist,bgrid=None,selected_scales=None,selected_rows=None,target_ids=None,Nup=None):
    start=time.monotonic();rs=Q(1);Nup=N//2 if Nup is None else Nup;Ndn=N-Nup;sectors=[m for m in (Nup,Ndn) if m>0];Sspin=len(sectors)
    assert Nup+Ndn==N and (Ndn==0 or Nup==Ndn)
    sh=concat([cast(q*stretch)[None] for q in shQ]);qc=concat([cast(q*stretch)[None] for q in qcQ])
    L=rational_interval(rsqrt(PI*N));Vbox=L*L;dk=2*pi/L
    M=int(np.ceil(float(sh.h[-1]/dk.l)))
    assert (dk*(M+1)).l>sh.h[-1]
    K=np.asarray(list(product(range(-M,M+1),repeat=2)),dtype=np.int32)
    z=np.sum(K*K,1)
    zr,inv=np.unique(z,return_inverse=True); rr=dk*sqrt(V(zr))
    # zero has exact mathematical radius
    rr.l[zr==0]=0;rr.h[zr==0]=0
    c,idx,inside=cells(rr,sh)
    keep=inside[inv]; K=K[keep]; z=z[keep]
    zr,ri,countsR=np.unique(z,return_inverse=True,return_counts=True)
    rr=dk*sqrt(V(zr));rr.l[zr==0]=0;rr.h[zr==0]=0
    c,_,inside=cells(rr,sh);assert np.all(inside)
    x=(rr-sh[c])/(sh[c+1]-sh[c])
    F=[((F0[k][:,c]*(1-x)+F0[k][:,c+1]*x)*V(((c[None,:]<th[:,None]) if k in (0,2) else (c[None,:]>=th[:,None])).astype(int))).clip0() for k in range(4)]
    A=(sq(F[0])*V(countsR)).sum(1)/Vbox; B=(sq(F[3])*V(countsR)).sum(1)/Vbox
    save=V(0.)
    for i,j in pairs:
        C=(F[0][i]*F[3][j]*V(countsR)).sum()/Vbox
        if (A[i]+B[j]).l>0: save=save+sq(C.clip0())/(A[i]+B[j])
    norm0=Sspin*(A.sum()+B.sum()-save)
    scaleQ=Q(selected_scales) if selected_scales is not None else Q(int(10000000000*.999999999/np.sqrt(norm0.h)),10000000000)
    scale=cast(scaleQ)
    norm1=norm0*sq(scale)
    assert norm1.h<1
    F[0]=F[0]*scale;F[3]=F[3]*scale
    cg=sq(F[1]).sum(0);ch=sq(F[2]).sum(0)
    kap1=posdot(F[0].T,F[1])+posdot(F[2].T,F[3])
    kap2=kap1.T
    # distinct orbit reps sorted absolute triple: exact multiplicities by enumerated cube
    reps,inds,counts=np.unique(np.sort(abs(K),axis=1),axis=0,return_index=True,return_counts=True)
    assert counts.sum()==len(K)
    maxdiff=int(8*M*M)
    q=dk*sqrt(V(np.arange(maxdiff+1)));q.l[0]=0;q.h[0]=0
    _,bi,ins=cells(q,qc);ins[0]=False
    beta=(beta0[bi]*V(ins.astype(int))).clip0()
    # w(q) = sqrt(8*pi*beta*(1-beta))*exp(-a²q²/8)/q; q=0 excluded.
    qsafe=V(np.where(np.arange(len(q.l))==0,1,q.l),np.where(np.arange(len(q.h))==0,1,q.h))

    active=ins & (np.asarray(D['beta_int'],dtype=np.int64)[bi]>0)
    support=np.zeros(len(active),bool);zs=np.arange(2*M+1)**2
    support[np.unique((zs[:,None]+zs[None,:]).ravel())]=True
    active=active & support
    beta.l[~active]=0;beta.h[~active]=0
    kernels=[('compact',lam) for lam in lamlist]+[('gaussian',a) for a in gaussianlist]
    ws=[];constants=[]
    for typ,split in kernels:
        a=cast(split)
        if typ=='gaussian':
            w=V(np.zeros_like(q.l),np.zeros_like(q.h));wa=sqrt((4*pi*erfc(a*q[active]/2)*beta[active]*(1-beta[active])/qsafe[active]).clip0()).clip0();w.l[active]=wa.l;w.h[active]=wa.h
            J=int(np.ceil(float((12/a/dk).h)));c0=sq(a)*sq(dk)/4
            one=np.zeros(J*J+1,dtype=np.int64);one[0]=1;one[np.arange(1,J+1)**2]=2
            mult=np.convolve(one,one);assert int(mult.sum())==(2*J+1)**2
            zs=np.flatnonzero(mult);zs=zs[zs>0];q2=sq(dk)*V(zs);qabs=sqrt(q2)
            selfsum=(V(mult[zs])*2*pi*erfc(a*qabs/2)/qabs).sum()/(2*Vbox)
            S=1+2*expneg(c0)/(1-expneg(3*c0))
            tail=4*expneg(c0*V((J+1)**2))/(1-expneg(c0*V(2*J+3)))*S
            tail=4*sqrt(pi)*tail/(a*sq(dk)*V((J+1)**2)*2*Vbox)
            selfup=selfsum+V(0,float(tail.h))
            const=-selfup-(N-1)*sqrt(pi)*a/Vbox+rational_interval(xi)/(2*L)
        else:
            vi=[planar(N,int(z),split) for z in np.flatnonzero(active)]
            v=V(np.zeros_like(q.l),np.zeros_like(q.h))
            v.l[active]=np.array([float(cast(l).l) for l,h in vi]);v.h[active]=np.array([float(cast(h).h) for l,h in vi])
            w=sqrt((2*v*beta*(1-beta)).clip0()).clip0()
            const=-cast(CSELF/split+CBACK*split);tail=V(0.);selfup=cast(CSELF/split)
        w.l[~active]=0;w.h[~active]=0
        ws.append(w);constants.append((const,tail,selfup))
    print('kernels prepared',N,str(stretch),len(kernels),'seconds',time.monotonic()-start,flush=True)
    # q=0 and beta=0 terms vanish identically; skip them, preserve all nonzero terms.
    kinetic=[];quad=[];lins=[[] for _ in kernels]
    for i,cnt in zip(inds,counts):
        q2=z+z[i]-2*(K@K[i]);assert q2.min()>=0 and q2.max()<=maxdiff
        mask=active[q2];q2=q2[mask];rp=ri[mask];rk=ri[i]
        k1,k2=kap1[rk,rp],kap2[rk,rp];delta=k1-k2
        T=sq(rr[rk])/2
        C=-cg[rk]+ch[rk]-(beta[q2]*(sq(k1)-sq(k2))).sum()/Vbox
        kinetic.append(T);quad.append(C)
        for ll,w in zip(lins,ws):ll.append((w[q2]*delta).sum()/Vbox)
    print('shared traversal',N,str(stretch),'seconds',time.monotonic()-start,flush=True)
    CH=(ch*V(countsR)).sum()/Vbox;T=stack(kinetic);C=stack(quad);CT=Sspin*CH*Vbox/N
    if bgrid is None:bgrid=sorted(set(Q(bi,40) for bi in range(121))|set(Q(bi,200) for bi in range(301)))
    for (typ,split),ll,(const,tail,selfup) in zip(kernels,lins,constants):
        B=stack(ll)
        print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"diagnostics":True,"kernel":typ,"row_norm_upper":float(norm1.h),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scale":str(scaleQ),"tail_upper":float(tail.h),"self_upper":float(selfup.h),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
        for r in META['instances']:
            id=r['instance_id']
            if r['n_sites']!=N or r['lattice']!='square' or r['params']['N_up']!=Nup or r['params']['N_dn']!=Ndn or id not in PRIOR or (target_ids is not None and id not in target_ids):continue
            if selected_rows is not None and id not in selected_rows.get((typ,str(split)),{}):continue
            R=cast(Q(str(r['params']['rs'])))
            bs=[Q(selected_rows[typ,str(split)][id])] if selected_rows is not None else bgrid
            bv=stack([cast(b) for b in bs])[:,None]
            # Exact interval lower endpoints, each b and actual momentum orbit.
            LL=T[None,:]/sq(R)+(bv*B[None,:]+sq(bv)*C[None,:])/R
            order=np.argsort(LL.l,axis=1);v=np.take_along_axis(LL.l,order,axis=1)
            cc=counts[order];cs=np.cumsum(cc,axis=1,dtype=np.int64)
            take=np.minimum(cc,np.maximum(0,Nup-(cs-cc)))
            assert np.all(take.sum(1)==Nup)
            outside=(sq(sh[-1])/2/sq(R)).l
            # Every filled lower endpoint below all outside kinetic costs.
            maxfilled=np.max(np.where(take>0,v,-np.inf),axis=1);valid=maxfilled<outside
            if not np.any(valid):continue
            fill=(V(v)*V(take)).sum(1)*Sspin/N
            lower=fill-sq(bv[:,0])*CT/R+const/R
            idx=int(np.argmax(np.where(valid,lower.l,-np.inf)));best=float(lower.l[idx])
            floor=Q((Q.from_float(best)*10**6).__floor__(),10**6);old=Q(PRIOR[id]['lower_rational'])
            print(json.dumps({"id":id,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"rs":str(Q(str(r['params']['rs']))),"b":str(bs[idx]),"scale":str(scaleQ),"lower_endpoint":best,"lower_rational":str(floor),"prior_lower_rational":str(old),"gain_over_prior_floor":float(floor-old),"kernel":typ}),flush=True)
    print('case finished',N,str(stretch),'seconds',time.monotonic()-start,flush=True)
if __name__=='__main__':
    # Initial representative N18 shared-grid validation against old run.
    run_multi(18,Q(4,5),[Q(27,20),Q(29,20),Q(37,20)],[Q(1,2),Q(11,20),Q(13,20)])
