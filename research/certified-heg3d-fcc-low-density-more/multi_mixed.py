from multi_ball import *
def run_mixed(N,Nup,stretch,kernels,bgrid=None):
    shape="fcc"; selected_scales=None; selected_rows=None; target_ids=None; tight_norm=True
    assert shape in ("fcc","bcc")
    wall_start=time.monotonic();rs=Q(1);scaleQ=Q(0);Ndn=N-Nup
    assert Nup+Ndn==N and Nup>=Ndn>=0
    sectors=[m for m in (Nup,Ndn) if m>0]; Sspin=len(sectors)
    sh=concat([cast(q*stretch)[None] for q in shQ]);qc=concat([cast(q*stretch)[None] for q in qcQ])
    rsv=cast(rs); mult=4 if shape=="fcc" else 2
    L=rational_interval(rcbrt(Q(4,3)*PI*N*mult)*rs)
    Vbox=L*L*L/mult; dk=2*pi/L
    M=int(np.ceil(float(sh.h[-1]/dk.l)))
    assert (dk*(M+1)).l>sh.h[-1]
    K=np.asarray(list(product(range(-M,M+1),repeat=3)),dtype=np.int32)
    parity=K%2
    K=K[np.all(parity==parity[:,0,None],axis=1) if shape=="fcc" else np.sum(parity,axis=1)%2==0]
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
    scales=[Q(x) for x in selected_scales] if selected_scales is not None else ([Q(int(100000000*.999998/np.sqrt(v)),100000000) for v in norm0.h] if tight_norm else [Q(int(100000*.9998/np.sqrt(v)),100000) for v in norm0.h])
    scale=stack([cast(x) for x in scales])
    norm1=norm0*sq(scale);assert np.all(norm1.h<1)
    F[0]=F[0]*scale[:,None,None]
    cg=ssq(F[1]).sum(0).sum(0);ch=ssq(F[2]).sum(0).sum(0)
    kap1=stack([sdot(F[0][i].T,F[1][i])+sdot(F[2][i].T,F[0][i]) for i in range(3)])
    kap2=V(kap1.l.transpose(0,2,1),kap1.h.transpose(0,2,1))
    # distinct orbit reps sorted absolute triple: exact multiplicities by enumerated cube
    reps,inds,counts=np.unique(np.sort(abs(K),axis=1),axis=0,return_index=True,return_counts=True)
    assert counts.sum()==len(K)
    maxdiff=int(12*M*M)
    q=dk*sqrt(V(np.arange(maxdiff+1)));q.l[0]=0;q.h[0]=0
    _,bi,ins=cells(q,qc);ins[0]=False
    beta=(beta0[bi]*V(ins.astype(int))).clip0()
    cq=cunit[:,bi]*V(ins.astype(int))[None,:]
    # w(q) = sqrt(8*pi*beta*(1-beta))*exp(-a²q²/8)/q; q=0 excluded.
    qsafe=V(np.where(np.arange(len(q.l))==0,1,q.l),np.where(np.arange(len(q.h))==0,1,q.h))
    ws=[]
    for kind,split in kernels:
        # Signed Fourier charge transform. No clipping of coefficient w.
        idx=ins & (np.asarray(D['beta_int'],dtype=np.int64)[bi]>0)
        va=sqrt((8*pi*beta[idx]*(1-beta[idx])).clip0())*(eta(q[idx],split) if kind=="mixture" else ball(q[idx]*cast(split)))/qsafe[idx]
        w=V(np.zeros_like(q.l),np.zeros_like(q.h))
        w.l[idx]=va.l;w.h[idx]=va.h;ws.append(w)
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
    for (kind,split),l in zip(kernels,lin):
        a=cast(split)
        B=stack(l)
        # Exact positive compact radial convolution. The finite pair/self Ewald
        # cancellation removes G_eta(0) and produces exact N² zero-mode cost.
        # All W periodic images, including self images, nonnegative and omitted.
        css=(Cself if kind=="mixture" else Q(3,5))/split;cb=(Cback if kind=="mixture" else Q(3,10))*split*split
        const=-cast(css+cb)
        print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"diagnostics":True,"kind":kind,"shape":shape,"row_norm_upper":float(np.max(norm1.h)),"mode_norm_uppers":norm1.h.tolist(),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scales":[str(x) for x in scales],"self_exact":str(css),"background_exact":str(cb),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
        # Exact dimensionless scaling of transferred radial orbitals and split.
        # b multiplies g,h only; does not affect CAR row normalization.
        for rs in sorted(Q(str(r["params"]["rs"])) for r in META["instances"] if r["lattice"]==shape and r["n_sites"]==N and r["params"]["N_up"]==Nup and r["params"]["N_dn"]==Ndn and (kind=="uniform" or Q(str(r["params"]["rs"]))==30)):
            R=cast(rs)
            best=None
            for b in bgrid:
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
            classical=kin0-cast(Q(9,10))/R
            id=f"HEG3D/{shape}_{N}_P_{Nup}_{Ndn}_{float(rs):g}"; prior=Q((Q.from_float(float(classical.l))*10**9).__floor__(),10**9)
            print(json.dumps({"kind":kind,"elementary_baseline_rational":str(prior),"gain_over_prior_floor":float(floor-prior),"id":id,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":str(split),"rs":str(rs),"b":best[1],"scales":[str(x) for x in scales],"lower_endpoint":best[0],"lower_rational":str(floor),"kinetic_electrostatic_comparison_lower":float(classical.l),"kinetic_electrostatic_comparison_upper":float(classical.h),"improvement_lower":float(floor)-float(classical.h)}),flush=True)

