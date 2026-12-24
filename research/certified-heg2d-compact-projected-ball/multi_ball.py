from run import *
import time
from projected import CSELF,CBACK,v1,root_bounds
from functools import lru_cache
@lru_cache(None)
def planar(N,z,lam):
 return v1(N,z,lam,exactpi.l,exactpi.h)
def run_multi(N,Nup,stretch,splits,selected_scales=None,selected_rows=None,bgrid=None,target_ids=None):
    wall_start=time.monotonic();rs=Q(1);scaleQ=Q(0);Ndn=N-Nup
    assert Nup+Ndn==N and Nup>=Ndn>=0
    sectors=[m for m in (Nup,Ndn) if m>0]; Sspin=len(sectors)
    sh=concat([cast(q*stretch)[None] for q in shQ]);qc=concat([cast(q*stretch)[None] for q in qcQ])
    rsv=cast(rs); lo,hi=root_bounds(PI.l*N,PI.h*N);L=rational_interval(I(lo,hi)*rs)
    Vbox=L*L*L; dk=2*pi/L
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
    F=[F0[k][...,c]*(1-x)+F0[k][...,c+1]*x for k in range(3)]
    norm0=Sspin*(ssq(F[0])*V(countsR)).sum(2).sum(1)/Vbox
    # Each mode has its own exact scalar CAR normalization; choose rational scale then assert.
    scales=[Q(x) for x in selected_scales] if selected_scales is not None else [Q(int(100000000*.999998/np.sqrt(v)),100000000) for v in norm0.h]
    scale=stack([cast(x) for x in scales])
    norm1=norm0*sq(scale);assert np.all(norm1.h<1)
    F[0]=F[0]*scale[:,None,None]
    cg=ssq(F[1]).sum(0).sum(0);ch=ssq(F[2]).sum(0).sum(0)
    kap1=stack([sdot(F[0][i].T,F[1][i])+sdot(F[2][i].T,F[0][i]) for i in range(3)])
    kap2=V(kap1.l.transpose(0,2,1),kap1.h.transpose(0,2,1))
    # distinct orbit reps sorted absolute triple: exact multiplicities by enumerated cube
    reps,inds,counts=np.unique(np.sort(abs(K),axis=1),axis=0,return_index=True,return_counts=True)
    assert counts.sum()==len(K)
    maxdiff=int(8*M*M)
    q=dk*sqrt(V(np.arange(maxdiff+1)));q.l[0]=0;q.h[0]=0
    _,bi,ins=cells(q,qc);ins[0]=False
    beta=(beta0[bi]*V(ins.astype(int))).clip0()
    cq=cunit[:,bi]*V(ins.astype(int))[None,:]
    # w(q) = sqrt(8*pi*beta*(1-beta))*exp(-a²q²/8)/q; q=0 excluded.
    qsafe=V(np.where(np.arange(len(q.l))==0,1,q.l),np.where(np.arange(len(q.h))==0,1,q.h))
    ws=[]
    for split in splits:
        idx=ins & (np.asarray(D['beta_int'],dtype=np.int64)[bi]>0)
        # Only possible integer squared differences in 2D grid (complete square up to 2M).
        support=np.zeros(len(idx),bool)
        zs=np.arange(2*M+1)**2;support[np.unique((zs[:,None]+zs[None,:]).ravel())]=True
        idx=idx & support
        vi=[planar(N,int(z),split) for z in np.flatnonzero(idx)]
        v=V(np.zeros_like(q.l),np.zeros_like(q.h))
        v.l[idx]=np.array([float(cast(l).l) for l,h in vi]);v.h[idx]=np.array([float(cast(h).h) for l,h in vi])
        w=sqrt((2*v*beta*(1-beta)).clip0()).clip0()
        w.l[~idx]=0;w.h[~idx]=0;ws.append(w)
    beta.l[~ins]=0;beta.h[~ins]=0
    # Exact q=0, out-of-support and beta=0 cells contribute identically zero.
    active=ins & (np.asarray(D["beta_int"],dtype=np.int64)[bi]>0)
    assert M<10000  # int32 three-component dot products remain below 3e8
    kinetic=[];lin=[[] for w in ws];quad=[]
    for step,(i,cnt) in enumerate(zip(inds,counts)):
        q2=z+z[i]-2*(K@K[i]);assert q2.min()>=0 and q2.max()<=maxdiff
        # Integer squared radii and cell occupancy are exact; no floating cutoff.
        mask=active[q2];q2=q2[mask];rp=ri[mask];rk=ri[i]
        # Three outward additions instead of generic signed reduction on a 3xN array.
        k1=sum((cq[m,q2]*kap1[m,rk,rp] for m in range(3)),V(0.))
        k2=sum((cq[m,q2]*kap2[m,rk,rp] for m in range(3)),V(0.))
        T=sq(rr[ri[i]])/2
        delta=k1-k2
        C=-cg[ri[i]]+ch[ri[i]]-(beta[q2]*(ssq(k1)-ssq(k2))).sum()/Vbox
        for l,w in zip(lin,ws):l.append((w[q2]*delta).sum()/Vbox)
        kinetic.append(T);quad.append(C)
        if step%500==0:print("orbit progress",N,step,len(inds),flush=True)
    print("orbit traversal seconds",N,time.monotonic()-wall_start,flush=True)
    CH=(ch*V(countsR)).sum()/Vbox
    T=stack(kinetic);C=stack(quad);CT=Sspin*CH*Vbox/N
    for split,l in zip(splits,lin):
        a=cast(split)
        B=stack(l)
        # Exact positive compact radial convolution. The finite pair/self Ewald
        # cancellation removes G_eta(0) and produces exact N² zero-mode cost.
        # All W periodic images, including self images, nonnegative and omitted.
        css=CSELF/split;cb=CBACK*split
        const=-cast(css+cb)
        print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"diagnostics":True,"row_norm_upper":float(np.max(norm1.h)),"mode_norm_uppers":norm1.h.tolist(),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scales":[str(x) for x in scales],"self_exact":str(css),"background_exact":str(cb),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
        # Exact dimensionless scaling of transferred radial orbitals and split.
        # b multiplies g,h only; does not affect CAR row normalization.
        for rs in sorted(Q(str(r["params"]["rs"])) for r in META["instances"] if r["n_sites"]==N and r["params"]["N_up"]==Nup and r["lattice"]=="square" and r["params"]["N_dn"]==Ndn and r["instance_id"] in PRIOR and (target_ids is None or r["instance_id"] in target_ids) and (selected_rows is None or r["instance_id"] in selected_rows[str(split)])):
            R=cast(rs)
            best=None
            for b in ([Q(selected_rows[str(split)][f"HEG2D/square_{N}_P_{Nup}_{Ndn}_{float(rs):g}"])] if selected_rows is not None else (bgrid if bgrid is not None else sorted(set(Q(bi,40) for bi in range(121)) | set(Q(bi,200) for bi in range(101))))):
                bv=cast(b)
                LL=T/sq(R)+(bv*B+sq(bv)*C)/R
                order=np.argsort(LL.l); csum=np.cumsum(counts[order]); v=LL.l[order]
                # Fill exact integer multiplicities, avoiding needless expansion of symmetry orbits.
                endpoints=[int(np.searchsorted(csum,m,side="left")) for m in sectors]
                if any(v[e] >= (sq(sh[-1])/2/sq(R)).l for e in endpoints):continue
                fill=V(0.)
                for m,e in zip(sectors,endpoints):
                    take=np.minimum(counts[order[:e+1]], m-np.concatenate([[0],csum[:e]]))
                    assert np.all(take>0) and int(take.sum())==m
                    fill=fill+(V(v[:e+1])*V(take)).sum()
                fill=fill/N
                lower=fill-sq(bv)*CT/R+const/R
                if best is None or lower.l>best[0]:best=(float(lower.l),str(b))
            if best is None:continue
            floor=Q((Q.from_float(best[0])*10**6).__floor__(),10**6)
            # elementary kinetic minus electrostatic inequality granted for jellium; scale comparison only.
            kin0=sq(dk)*V(sum(int(np.sort(z)[:m].sum()) for m in sectors))/(2*N)/sq(R)
            classical=kin0
            id=f"HEG2D/square_{N}_P_{Nup}_{Ndn}_{float(rs):g}"; prior=Q(PRIOR[id]["lower_rational"])
            print(json.dumps({"prior_lower_rational":str(prior),"gain_over_prior_floor":float(floor-prior),"id":id,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"rs":str(rs),"b":best[1],"scales":[str(x) for x in scales],"lower_endpoint":best[0],"lower_rational":str(floor),"free_kinetic_lower":float(classical.l),"free_kinetic_upper":float(classical.h),"improvement_lower":float(floor-prior)}),flush=True)

if __name__=='__main__':
    for p in map(Q,['0.65','0.7','0.75','0.8','0.85','0.9']):
        run_multi(18,9,p,list(map(Q,['0.8','1','1.2','1.4','1.6','1.8','2','2.4','2.8'])))
