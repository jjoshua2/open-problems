from run import *
import time
W=json.load(open('ballmix_rational_candidate.json'))
active_base=[(Q(r),Q(w,W['mass_den'])) for r,w in zip(W['radii'],W['mass_num']) if w]
assert all(r>0 and w>0 for r,w in active_base) and sum(w for r,w in active_base)==1
Cself=sum(w*z*(Q(3,2)/max(r,t)-Q(3,10)*min(r,t)**2/max(r,t)**3) for r,w in active_base for t,z in active_base)/2
Cback=Q(3,10)*sum(w*r*r for r,w in active_base)
assert Cself==Q(W['Cself_exact']) and Cback==Q(W['Cback_exact'])
def sincos(x):
 nround=np.rint((x.l+x.h)/float(pi.l)).astype(np.int64)
 y=x-V(nround)*pi/2
 assert y.abs().max_upper()<1
 y2=sq(y.abs())
 ts=y;ss=y;tc=V(np.ones_like(y.l));ccs=tc
 for j in range(1,13):
  ts=ts*y2/((2*j)*(2*j+1));tc=tc*y2/((2*j-1)*(2*j))
  ss=ss-ts if j%2 else ss+ts;ccs=ccs-tc if j%2 else ccs+tc
 se=float(cast(Q(1,math.factorial(26))).h);ce=float(cast(Q(1,math.factorial(25))).h)
 ss=ss+V(-se,se);ccs=ccs+V(-ce,ce)
 # n mod 4 gives exact quadrant rotation.
 q=nround%4
 sl=np.select([q==0,q==1,q==2],[ss.l,ccs.l,-ss.h],default=-ccs.h)
 sh=np.select([q==0,q==1,q==2],[ss.h,ccs.h,-ss.l],default=-ccs.l)
 cl=np.select([q==0,q==1,q==2],[ccs.l,-ss.h,-ccs.h],default=ss.l)
 ch=np.select([q==0,q==1,q==2],[ccs.h,-ss.l,-ccs.l],default=ss.h)
 return V(sl,sh),V(cl,ch)
def ball(x,want_deriv=False):
 x=x.clip0();small=x.h<=1.1;lo=np.zeros_like(x.l);hi=np.zeros_like(x.h);dl=np.zeros_like(x.l);dh=np.zeros_like(x.h)
 if np.any(small):
  y=x[small];z=sq(y);term=V(np.ones_like(y.l));acc=term
  for j in range(1,13):
   term=term*z/((2*j)*(2*j+3));acc=acc-term if j%2 else acc+term
  rem=term*z/(26*29)
  v=V((acc-rem).l,acc.h);lo[small]=v.l;hi[small]=v.h
  if want_deriv:
   t=y/5;ac=-t
   for j in range(2,13):
    t=t*z/(2*(j-1)*(2*j+3));ac=ac-t if j%2 else ac+t
   rem=t*z/(2*12*29);vv=V((ac-rem).l,ac.h);dl[small]=vv.l;dh[small]=vv.h
 if np.any(~small):
  y=x[~small];assert y.l.min()>1
  s,c=sincos(y);v=3*(s-y*c)/(sq(y)*y);lo[~small]=v.l;hi[~small]=v.h
  if want_deriv:
   dv=3*((sq(y)-3)*s+3*y*c)/sq(sq(y));dl[~small]=dv.l;dh[~small]=dv.h
 return (V(lo,hi),V(dl,dh)) if want_deriv else V(lo,hi)

def eta(q,scale):
    ans=V(np.zeros_like(q.l))
    for r,w in active_base:ans=ans+cast(w)*ball(q*cast(r*scale))
    return ans

def run_multi(N,Nup,stretch,splits,selected_scales=None,selected_rows=None,bgrid=None,target_ids=None,tight_norm=False,dump_profiles=None):
    wall_start=time.monotonic();rs=Q(1);scaleQ=Q(0);Ndn=N-Nup
    assert Nup+Ndn==N and Nup>=Ndn>=0
    sectors=[m for m in (Nup,Ndn) if m>0]; Sspin=len(sectors)
    sh=concat([cast(q*stretch)[None] for q in shQ]);qc=concat([cast(q*stretch)[None] for q in qcQ])
    rsv=cast(rs); L=rational_interval(rcbrt(Q(4,3)*PI*N)*rs)
    Vbox=L*L*L; dk=2*pi/L
    M=int(np.ceil(float(sh.h[-1]/dk.l)))
    assert (dk*(M+1)).l>sh.h[-1]
    K=np.asarray(list(product(range(-M,M+1),repeat=3)),dtype=np.int32)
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
    for split in splits:
        # Signed Fourier charge transform. No clipping of coefficient w.
        idx=ins & (np.asarray(D['beta_int'],dtype=np.int64)[bi]>0)
        density=split
        assert all(r>0 and w>=0 for r,w in density) and sum(w for r,w in density)==1
        charge=sum((cast(w)*ball(q[idx]*cast(r)) for r,w in density if w),V(np.zeros_like(q[idx].l)))
        va=sqrt((8*pi*beta[idx]*(1-beta[idx])).clip0())*charge/qsafe[idx]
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
    if dump_profiles:
        # Numerical optimization input only. Exact selected replay recomputes all intervals.
        np.savez(dump_profiles,T=(T.l+T.h)/2,C=(C.l+C.h)/2,CT=(CT.l+CT.h)/2,
                 B=np.array([(stack(x).l+stack(x).h)/2 for x in lin]),counts=counts,
                 N=N,Nup=Nup,radii=[float(x[0][0]) for x in splits],stretch=str(stretch))
        return
    for split,l in zip(splits,lin):
        density=split
        key=";".join(str(r)+":"+str(w) for r,w in density)
        B=stack(l)
        # Exact positive compact radial convolution. The finite pair/self Ewald
        # cancellation removes G_eta(0) and produces exact N² zero-mode cost.
        # All W periodic images, including self images, nonnegative and omitted.
        css=sum(w*z*(Q(3,2)/max(r,t)-Q(3,10)*min(r,t)**2/max(r,t)**3) for r,w in density for t,z in density)/2
        cb=Q(3,10)*sum(w*r*r for r,w in density)
        const=-cast(css+cb)
        print(json.dumps({"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":key,"diagnostics":True,"row_norm_upper":float(np.max(norm1.h)),"mode_norm_uppers":norm1.h.tolist(),"grid":len(K),"orbits":len(inds),"radius_shells":len(zr),"scales":[str(x) for x in scales],"self_exact":str(css),"background_exact":str(cb),"constant_lower":float(const.l),"CH_upper":float(CH.h)}),flush=True)
        # Exact dimensionless scaling of transferred radial orbitals and split.
        # b multiplies g,h only; does not affect CAR row normalization.
        for rs in sorted(Q(str(r["params"]["rs"])) for r in META["instances"] if r["n_sites"]==N and r["params"]["N_up"]==Nup and r["instance_id"] in PRIOR and (target_ids is None or r["instance_id"] in target_ids) and (selected_rows is None or r["instance_id"] in selected_rows[key])):
            R=cast(rs)
            best=None
            for b in ([Q(selected_rows[key][f"HEG3D/sc_{N}_P_{Nup}_{Ndn}_{float(rs):g}"])] if selected_rows is not None else (bgrid if bgrid is not None else sorted(set(Q(bi,40) for bi in range(81)) | set(Q(bi,200) for bi in range(101))))):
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
            id=f"HEG3D/sc_{N}_P_{Nup}_{Ndn}_{float(rs):g}"; prior=Q(PRIOR[id]["lower_rational"])
            print(json.dumps({"prior_lower_rational":str(prior),"gain_over_prior_floor":float(floor-prior),"id":id,"N":N,"Nup":Nup,"Ndn":Ndn,"stretch":str(stretch),"split":key,"rs":str(rs),"b":best[1],"scales":[str(x) for x in scales],"lower_endpoint":best[0],"lower_rational":str(floor),"kinetic_electrostatic_comparison_lower":float(classical.l),"kinetic_electrostatic_comparison_upper":float(classical.h),"improvement_lower":float(floor)-float(classical.h)}),flush=True)

