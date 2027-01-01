"""Prospective SOURCE-ONLY draft; do not execute before independently reviewed reservation and authorization.
Independent stored-configuration log-amplitude audit, not a sampler, energy calculation, or record proof.
"""
import argparse, ast, hashlib, io, itertools, json, math, os, pathlib, re, resource, time, zipfile

ARCHIVE="4c03a69476fdf359590177cd81f58128f3af23639713dfc13f22e5dfc03e983d"
MANIFEST="eaa39623c54d7aec5b77e31f78a475fc74788fe2ed5ce03c95c1e6d22f7551ec"
SOURCE="f57904a45547d6970ca49a37ef92b1808339f8e48b7555dfa1fad9712f490e6d"
PREFIX="qmbl-qualifiers-growing/"
# rs, parameter bytes, configuration bytes, instance metadata bytes, archived logpsi receipt bytes
PINS={
 "Q061":(100,"0845e826e98cd18e06d5dbede65b1d9b1b9aa2ee0d6936559a6f25cbcfcaa52e","6165a211bfab3d77c9c738efbdbec04e5b55fb329244e78578b0c6fa006b36e8","3df6c1129df30f96642621c3e993637f57d989172a3e00d9b656d2b4dab56abb","cd82a3f2a6bf9f9d77c8fe9616916bb2eace3d017a11f2f9a108052bed8f903c"),
 "Q062":(30,"43aec196678945798f1ae68a23d122461f291849f11ba03720261f974cb69ed0","36ee67bfebef4b1d266bdebd61adf04c0f197bab17824d4cb3239526b2b3b4e5","6459126dc0ba400e18c11f9af4a70eb1e520c917747a518deca61c6e7c7552f3","9c92ce3eacebb3dd6c4c539ae92452c7db8d088f9c520a69adbfb94887248dfb"),
 "Q063":(40,"a75d20806bf74ccadadaf70950dd1e4078ea09730956865e853042dd22f4426e","f76446a70d0fe26cea9bad0ecb6ca01f0c7e43ec52e3f5e1200e28498abd2cc0","478fc472b72f35d4f2ef5d93a9aa41109fdef9cf45cbff99bc06efa07f7d65b6","5ae4f5ab5d54cc7538df86a9bf3985f3b9d94f4c5b456e0b63fd48c96b336711"),
 "Q065":(60,"54686a5febe75237ad300528b8b6b5980930cf13793f0332756e68d998d1c0c3","a01473dff6c69c6f70d198588b65c1aae2887ff5e7b9c2b42b4e38c518093bf8","f5ae831230c7968ec3b53961d31d2f06c88a38c25bb62af7c06dccea50e2b0ad","cd82a3f2a6bf9f9d77c8fe9616916bb2eace3d017a11f2f9a108052bed8f903c"),
 "Q067":(80,"12c2b05a5369c8ee7d9520080461a02cf9bd7a380406e8c846a7f7c2d6a20fd6","2e0e51a4d07f9fad7aaa8aa2225c13f5b5214328f1f069e2d5b45dba30bd15cc","56cfecac703e4c27a17d34b4ed30b378896b114e93889b57f027541b97044f60","71a3deb08fbab015b312d9f18e4327d76a6e7cce43c86c17601b989a34678df1"),
}
N=229
ABS_TOL=1e-8
PHASE_TOL=1e-8
RCOND_MIN=1e-8
MESH_MAX=32
SCRATCH_CAP=16*2**20
PARAM_SPEC={k:("<f8",shape) for k,shape in {
 "m_up":(114,3),"m_dn":(0,3),"cap":(),"u_same":(9,),"u_opp":(9,),"pc":(8,),"ps":(8,),"T":(8,8),"eta_same":(8,),"eta_opp":(8,)
}.items()}
CONFIG_SPEC={"x":("<f8",(16,687)),"logpsi":("<c16",(16,))}
NP=None
DEADLINE=None

def require(ok,why):
    if not ok: raise ValueError(why)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def emit(**q):
    print(json.dumps(q,sort_keys=True,separators=(",",":"),allow_nan=False),flush=True)

def checked_json(data):
    def pairs(rows):
        d={}
        for k,v in rows:
            require(k not in d,"duplicate JSON key")
            d[k]=v
        return d
    def bad(x): raise ValueError("nonfinite JSON")
    return json.loads(data,object_pairs_hook=pairs,parse_constant=bad)

def clock():
    require(time.time()<DEADLINE,"absolute deadline")

def safe_info(z,expected=None):
    info=z.infolist()
    names=[v.filename for v in info]
    require(len(names)==len(set(names)),"duplicate zip names")
    require(all(not v.is_dir() and not v.filename.startswith("/") and "\\" not in v.filename and ".." not in pathlib.PurePosixPath(v.filename).parts and not v.flag_bits&1 and v.file_size>=0 for v in info),"unsafe member")
    require(sum(v.file_size for v in info)<SCRATCH_CAP,"expansion cap")
    if expected is not None: require(set(names)==expected,"archive member closure")
    return names

def archive_bytes(path):
    require(path.is_file() and not path.is_symlink() and path.stat().st_size<2**20,"archive file metadata")
    raw=path.read_bytes()
    require(sha(raw)==ARCHIVE,"exact ZIP")
    return raw

def verify_manifest(z):
    names=safe_info(z)
    b=z.read(PREFIX+"MANIFEST.sha256")
    require(sha(b)==MANIFEST and len(names)==86,"manifest identity")
    seen=set()
    for line in b.decode("ascii").splitlines():
        h,p=line.split("  ",1)
        name=PREFIX+p
        require(re.fullmatch(r"[0-9a-f]{64}",h) and name not in seen and name in names,"manifest row")
        require(sha(z.read(name))==h,"manifest hash "+name)
        seen.add(name)
    require(len(seen)==85 and set(names)==seen|{PREFIX+"MANIFEST.sha256"},"manifest exact closure")

def npz(raw,spec):
    require(len(raw)<2**20,"NPZ input cap")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        safe_info(z,{k+".npy" for k in spec})
        for k,(dtype,shape) in spec.items():
            b=z.read(k+".npy")
            require(b[:8]==b"\x93NUMPY\x01\x00","NPY v1")
            n=int.from_bytes(b[8:10],"little")
            require(0<n<=4096 and len(b)>=10+n,"NPY header cap")
            h=ast.literal_eval(b[10:10+n].decode("ascii"))
            require(type(h) is dict and set(h)=={"descr","fortran_order","shape"} and h["descr"]==dtype and h["fortran_order"] is False and type(h["shape"]) is tuple and h["shape"]==shape and all(type(v) is int for v in h["shape"]),"NPY exact metadata")
            require(len(b)==10+n+math.prod(shape)*NP.dtype(dtype).itemsize,"NPY exact byte length")
    with NP.load(io.BytesIO(raw),allow_pickle=False) as f:
        require(set(f.files)==set(spec),"NPZ keys")
        a={k:f[k] for k in spec}
    for k,(dtype,shape) in spec.items():
        require(a[k].dtype.str==dtype and a[k].shape==shape and a[k].flags.c_contiguous and NP.isfinite(a[k]).all(),"finite exact array "+k)
    return a

def source_tie_risk(c,best2):
    # The supplied source minimizes its cube absolute coordinates and tests
    # a>low on each coordinate. If two minima tie, its shift may contain only
    # one coordinate (not an FCC translation). Near ties can round differently
    # in independent implementations. This is a conservative *rejection*
    # guard only; the evaluator never uses any of these hypothetical vectors.
    guard=256*NP.finfo(NP.float64).eps
    a=NP.abs(c)
    ordered=NP.sort(a,axis=-1)
    low=ordered[...,0]
    near=(ordered[...,1]-low<=guard)
    possible=near&(a.sum(axis=-1)-low>=0.5-guard)
    definitely_high=a>low[...,None]+guard
    # At least one coordinate must remain unshifted (a minimum). Every
    # definitely high coordinate must shift when the threshold is active.
    # For tied/near-tied coordinates conservatively allow any remaining subset.
    # If threshold is uncertain, also permit the unshifted vector.
    danger=(best2<=0.125+guard)
    unshift_uncertain=(a.sum(axis=-1)-low<=0.5+guard)
    danger |= unshift_uncertain&(NP.sum(c*c,axis=-1)<=0.125+guard)
    for bits in itertools.product((False,True),repeat=3):
        if all(bits): continue
        mask=NP.array(bits,dtype=bool)
        plausible=NP.all(~definitely_high|mask,axis=-1)
        z=c-NP.where(mask,0.5*NP.sign(c),0.0)
        danger |= plausible&(NP.sum(z*z,axis=-1)<=0.125+guard)
    return possible&danger

def centered_nearest(d,allow_test_cutoff_tie=False,allow_test_source_tie=False):
    # d in conventional cube units. Each component is reduced to [-1/2,1/2].
    # For origin sublattice each coordinate is closest independently. For each
    # of the other three sublattices, the two half-shifted coordinates each
    # choose +/-1/2 independently, the third chooses zero. Thus these 13 shifts
    # exhaust nearest vectors (including both half-shift signs at ties).
    c=d-NP.rint(d)
    best=c.copy()
    best2=NP.sum(c*c,axis=-1)
    second=NP.full(best2.shape,NP.inf)
    for i,j in itertools.combinations(range(3),2):
        for u,v in itertools.product((-0.5,0.5),repeat=2):
            t=NP.zeros(3);t[i]=u;t[j]=v
            z=c-t
            z2=NP.sum(z*z,axis=-1)
            take=z2<best2
            second=NP.where(take,best2,NP.minimum(second,z2))
            best=NP.where(take[...,None],z,best)
            best2=NP.minimum(best2,z2)
    if not allow_test_source_tie:
        require(not NP.any(source_tie_risk(c,best2)),"source minimum-tie could change active support")
    # Integer-cube reduction ties for a zero-shift coordinate are at |c_i|=1/2,
    # outside the inscribed cutoff sqrt(1/8). FCC Voronoi ties cannot occur
    # strictly within that cutoff. Refuse any near-tie that could affect support.
    guard=256*NP.finfo(NP.float64).eps
    ambiguous=(second-best2<=guard)
    require(not NP.any(ambiguous&(best2<0.125-guard)),"near tie inside support")
    # Do not silently resolve float ambiguity near active cutoff. Exact synthetic
    # boundary fixtures explicitly permit it, actual uploaded rows fail closed.
    if not allow_test_cutoff_tie:
        require(not NP.any(ambiguous&(best2<=0.125+guard)),"ambiguous nearest at active cutoff")
    return best,best2,int(NP.count_nonzero(ambiguous)),int(NP.count_nonzero(ambiguous&(NP.abs(best2-0.125)<=guard)))

def shell_data(ac):
    # Reciprocal basis rows of primitive FCC basis: explicit integer vectors
    # x=(-1,1,1), y=(1,-1,1), z=(1,1,-1); (2pi/ac) multiplier.
    matrix=NP.array([[-1,1,1],[1,-1,1],[1,1,-1]],dtype=NP.int64)
    rows=[]
    for v in itertools.product(range(-4,5),repeat=3):
        first=next((n for n in v if n),0)
        if first>0:
            out=tuple(sum(v[i]*int(matrix[i,j]) for i in range(3)) for j in range(3))
            rows.append((sum(x*x for x in out),out))
    levels=sorted({label for label,_ in rows})[:8]
    rank={a:i for i,a in enumerate(levels)}
    selected=[(rank[label],g) for label,g in rows if label in rank]
    return matrix*(2*math.pi/ac),NP.array([g for _,g in selected],dtype=NP.float64)*(2*math.pi/ac),NP.array([k for k,_ in selected],dtype=NP.int64),levels

def poly_power(x,coef):
    # Direct coefficient-power dot, not Horner and not a source function import.
    return (x-1)**3 * sum(float(a)*x**k for k,a in enumerate(coef))

def eval_state(x,p,rs):
    clock()
    ac=(16*math.pi*N/3)**(1/3)*rs
    require(NP.isfinite(x).all() and NP.max(NP.abs(x))<=MESH_MAX*ac,"unchecked coordinate range")
    r=x.reshape(N,3)/ac
    d,d2,ties,cut_ties=centered_nearest(r[:,None,:]-r[None,:,:])
    # Distances and nearest vectors in bohr. Outside support use x=1 exactly;
    # diagonal is excluded rather than adding an artificial far diagonal.
    xx=NP.minimum(NP.sqrt(8*d2),1.0)
    NP.fill_diagonal(xx,1.0)
    dbohr=d*ac
    z=(xx-1)**3
    u=poly_power(xx,p["u_same"])
    eta=poly_power(xx,p["eta_same"])
    la=float(NP.triu(u,1).sum(dtype=NP.float64))
    B,G,shell,levels=shell_data(ac)
    # All spins are up, so spin-density equals charge-density exactly.
    wave=NP.exp(1j*((r*ac)@G.T))
    mod=NP.abs(wave.sum(axis=0))**2-N
    la+=float(NP.dot((p["pc"]+p["ps"])[shell],mod))
    # Only the same-spin four vector channels are nonzero.
    V=NP.stack([NP.einsum("ij,ijk->ik",z*xx**k,dbohr,optimize=True) for k in range(4)])
    W=NP.einsum("aic,ab,bic->i",V,p["T"][:4,:4],V,optimize=True)
    cap=float(p["cap"])
    require(cap>0,"positive cap")
    la+=cap*float(NP.tanh(W/cap).sum(dtype=NP.float64))
    y=r*ac+NP.einsum("ij,ijk->ik",eta,dbohr,optimize=True)
    # Preserve orbital order from parameter file, and concatenate all cosine
    # columns then all sine columns: changing order changes the wavefunction sign.
    m=p["m_up"]
    phase=y@(m@B).T
    mat=NP.concatenate((NP.ones((N,1)),NP.cos(phase),NP.sin(phase)),axis=1)
    require(mat.shape==(N,N) and NP.isfinite(mat).all(),"determinant input")
    sign,logdet=NP.linalg.slogdet(mat)
    singular=NP.linalg.svd(mat,compute_uv=False)
    rcond=float(singular[-1]/singular[0])
    require(sign in (-1.,1.) and math.isfinite(logdet) and math.isfinite(rcond) and rcond>=RCOND_MIN,"ill-conditioned or singular determinant")
    ans=la+float(logdet)
    require(math.isfinite(ans),"nonfinite log amplitude")
    return ans,int(sign),rcond,ties,cut_ties,levels

def phase_sign(phase):
    # Phase measured modulo 2pi, but never discard sign by comparing magnitudes.
    require(math.isfinite(phase),"nonfinite ref phase")
    d0=abs(math.remainder(phase,2*math.pi))
    d1=abs(math.remainder(phase-math.pi,2*math.pi))
    require(min(d0,d1)<=PHASE_TOL,"reference not real-phase +/-")
    return (1 if d0<d1 else -1),min(d0,d1)

def test_geometry():
    # Unrelated normalized coordinates, not measured configurations.
    d=NP.array([[0,0,0],[.12,.09,.02],[.49,.49,0],[.49,0,.49],[0,.49,.49],[.25,.25,0],[.5,0,0],[1.49,-1.49,0]],dtype=NP.float64)
    _,q,_,_=centered_nearest(d,allow_test_cutoff_tie=True,allow_test_source_tie=True)
    expect=NP.array([0,.0229,.0002,.0002,.0002,.125,.25,.0002])
    require(NP.max(NP.abs(q-expect))<=1e-14,"direct nearest fixtures")
    # Independent wide brute shell enumeration on unrelated deterministic points.
    d=NP.array(list(itertools.product((-1.49,-.49,-.125,0,.125,.49,1.49),repeat=3)),dtype=NP.float64)
    brute=NP.full(len(d),NP.inf)
    for t in itertools.product(range(-2,3),repeat=3):
        for h in ((0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)):
            z=d-(NP.array(t)+h)
            brute=NP.minimum(brute,NP.sum(z*z,axis=-1))
    _,q,_,_=centered_nearest(d,allow_test_cutoff_tie=True,allow_test_source_tie=True)
    require(NP.max(NP.abs(q-brute))<1e-14,"direct nearest independent enumeration")
    # Literal unrelated defect: true FCC nearest must move two coordinates,
    # whereas a tied source may move only x, an inadmissible translation.
    d_bad=NP.array([[.4,.2,.2]],dtype=NP.float64)
    _,q,_,_=centered_nearest(d_bad,allow_test_cutoff_tie=True,allow_test_source_tie=True)
    wrong=d_bad-NP.array([.5,0,0],dtype=NP.float64)
    require(abs(float(q[0])-.14)<=1e-14 and abs(float(NP.sum(wrong*wrong))-.09)<=1e-14,"source tie defect fixture geometry")
    require(bool(source_tie_risk(d_bad,q)[0]),"source tie risk not detected")
    try: centered_nearest(d_bad)
    except ValueError as exc: require(str(exc)=="source minimum-tie could change active support","wrong defect rejection")
    else: raise ValueError("source tie defect accepted")
    require(phase_sign(0.0)[0]==1 and phase_sign(-math.pi)[0]==-1 and phase_sign(math.pi)[0]==-1,"sign control")
    try: phase_sign(math.pi/2)
    except ValueError: pass
    else: raise ValueError("phase mutation accepted")
    emit(event="generic_controls",geometry_rows=351,source_tie_defect_controls=1,phase_controls=4,status="PASS")

def audit(z,q,expected):
    rs,*digests=expected
    base=PREFIX+"qualifiers/"+q+"/entry/"
    names=("state.py","params.npz","configs.npz","instance.json","logpsi-check.txt")
    files={k:z.read(base+k) for k in names}
    require([sha(files[k]) for k in names]==[SOURCE,*digests],"exact entry custody")
    # Source bytes are hashed, never parsed/imported/executed.
    inst=checked_json(files["instance.json"])
    require(inst=={"model":"HEG3D","lattice":"fcc","n_sites":N,"boundary":"P","params":{"N_up":N,"N_dn":0,"rs":rs,"twist":"Gamma"},"instance_id":f"HEG3D/fcc_229_P_229_0_{rs}","rows":[]},"exact instance")
    require(type(inst["params"]["rs"]) is int,"integer rs")
    archived=checked_json(files["logpsi-check.txt"])
    require(archived.get("n")==16 and archived.get("pass") is True,"original receipt structure")
    p=npz(files["params.npz"],PARAM_SPEC)
    c=npz(files["configs.npz"],CONFIG_SPEC)
    m=p["m_up"]
    require(NP.all(m==NP.rint(m)) and NP.max(NP.abs(m))<=32,"integer orbitals")
    modes=[tuple(map(int,v)) for v in m]
    require((0,0,0) not in modes and len(set(modes))==114 and not set(modes)&{tuple(-v for v in x) for x in modes},"distinct paired orbitals")
    outcomes=[]
    for i,(x,ref) in enumerate(zip(c["x"],c["logpsi"],strict=True)):
        ans,sign,rc,ties,ct,labels=eval_state(x,p,rs)
        expected_sign,perr=phase_sign(float(ref.imag))
        diff=ans-float(ref.real)
        require(abs(diff)<=ABS_TOL and sign==expected_sign,"stored logpsi mismatch "+q+" row "+str(i))
        outcomes.append((ans,sign))
        emit(event="stored",q=q,row=i,logabs_difference=diff,sign=sign,ref_sign=expected_sign,ref_phase_error=perr,rcond=rc,near_ties=ties,cutoff_ties=ct)
    # Five variants of fixed row0: one same-spin swap; one primitive FCC shift
    # per direction; and a conventional cube translation. No random draws.
    x=c["x"][0].copy().reshape(N,3)
    ac=(16*math.pi*N/3)**(1/3)*rs
    controls=[]
    sw=x.copy();sw[[0,1]]=sw[[1,0]];controls.append(("swap_0_1",sw,-1))
    for name,v in (("primitive_0",(0,.5,.5)),("primitive_1",(.5,0,.5)),("primitive_2",(.5,.5,0)),("cube_0",(1,0,0))):
        y=x.copy();y[0]+=ac*NP.array(v);controls.append((name,y,1))
    refa,refs=outcomes[0]
    for name,y,s in controls:
        a,g,rc,ties,ct,_=eval_state(y.reshape(-1),p,rs)
        require(abs(a-refa)<=ABS_TOL and g==s*refs,"transformation mismatch "+q+" "+name)
        emit(event="transform",q=q,name=name,logabs_difference=a-refa,sign=g,expected_sign=s*refs,rcond=rc,near_ties=ties,cutoff_ties=ct)
    emit(event="candidate",q=q,rs=rs,stored_rows=16,transforms=5,shell_labels=labels,status="PASS")

def verify_prelock(path,expected):
    require(re.fullmatch("[0-9a-f]{64}",expected) and path.is_file() and not path.is_symlink(),"prelock path/hash")
    base=path.resolve().parent
    raw=path.read_bytes()
    require(len(raw)<65536 and sha(raw)==expected,"exact prelock digest")
    names=set()
    for line in raw.decode("ascii").splitlines():
        h,name=line.split("  ",1)
        rel=pathlib.PurePosixPath(name)
        require(re.fullmatch("[0-9a-f]{64}",h) and name==rel.as_posix() and not rel.is_absolute() and "." not in rel.parts and ".." not in rel.parts and name not in names and "\\" not in name,"prelock path closure")
        f=base
        for part in rel.parts:
            f=f/part
            require(not f.is_symlink(),"prelock symlink")
        require(f.is_file() and f.stat().st_size<SCRATCH_CAP and sha(f.read_bytes())==h,"prelock member hash "+name)
        names.add(name)
    source=pathlib.Path(__file__).resolve().relative_to(base).as_posix()
    require({source,"SOURCE-ROLE.json","DESIGN.md","REVIEW.md","CLAIM.md"}<=names,"prelock required files")
    role=checked_json((base/"SOURCE-ROLE.json").read_bytes())
    require(role=={"scope":"FCC229-UPLOADED-LOGPSI-ONLY","archive_sha256":ARCHIVE,"archive_role":"uploaded-fixed-configurations-only","source_sha256":SOURCE},"prelock source/archive role")
    return len(names)

def main():
    global NP,DEADLINE
    ap=argparse.ArgumentParser()
    ap.add_argument("--archive",type=pathlib.Path,required=True)
    ap.add_argument("--authorization",type=pathlib.Path,required=True)
    ap.add_argument("--authorization-sha256",required=True)
    ap.add_argument("--prelock",type=pathlib.Path,required=True)
    ap.add_argument("--prelock-sha256",required=True)
    a=ap.parse_args()
    require(resource.getrlimit(resource.RLIMIT_AS)==(2**30,2**30),"hard AS cap")
    require(a.authorization.is_file() and not a.authorization.is_symlink() and a.authorization.stat().st_size<4096,"authorization file")
    auth_raw=a.authorization.read_bytes()
    require(re.fullmatch("[0-9a-f]{64}",a.authorization_sha256) and sha(auth_raw)==a.authorization_sha256,"exact authorization digest")
    auth=checked_json(auth_raw)
    require(set(auth)=={"status","scope","claim_commit","source_sha256","archive_sha256","start_epoch","hard_epoch","cpu","prelock_sha256"} and auth["status"]=="PASS" and auth["scope"]=="FCC229-UPLOADED-LOGPSI-ONLY","exact authorization")
    require(type(auth["start_epoch"]) is int and type(auth["hard_epoch"]) is int and 0<auth["hard_epoch"]-auth["start_epoch"]<=120 and auth["start_epoch"]<=time.time()<auth["hard_epoch"],"one fixed clock")
    require(type(auth["cpu"]) is int and os.sched_getaffinity(0)=={auth["cpu"]},"one CPU")
    require(re.fullmatch("[0-9a-f]{40}",auth["claim_commit"]) and auth["source_sha256"]==sha(pathlib.Path(__file__).read_bytes()) and auth["archive_sha256"]==ARCHIVE,"auth input identity")
    DEADLINE=auth["hard_epoch"]
    require(auth["prelock_sha256"]==a.prelock_sha256,"authorization/prelock binding")
    members=verify_prelock(a.prelock,a.prelock_sha256)
    clock()
    # Root must enforce hard wall deadline externally too. Reject broad numerical
    # threading; no file-writing, archive extraction, acceleration or dynamic code.
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
        require(os.environ.get(k)=="1","one-thread environment "+k)
    import numpy as np
    from threadpoolctl import threadpool_info
    NP=np
    pools=threadpool_info()
    require(all(v.get("num_threads")==1 for v in pools),"one native thread per pool")
    emit(event="runtime",scope=auth["scope"],claim=auth["claim_commit"],source=auth["source_sha256"],archive=ARCHIVE,numpy=np.__version__,threadpools=pools,cpu=auth["cpu"],start=auth["start_epoch"],hard=DEADLINE,authorization=a.authorization_sha256,prelock=a.prelock_sha256,prelock_members=members,AS_bytes=2**30)
    test_geometry()
    with zipfile.ZipFile(io.BytesIO(archive_bytes(a.archive))) as z:
        verify_manifest(z)
        for q,expect in PINS.items():
            audit(z,q,expect)
    clock()
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    require(rss*1024<512*2**20,"RSS cap")
    emit(event="terminal",status="PASS",candidates=5,stored_rows=80,transforms=25,max_RSS_KiB=rss,finish=time.time())

if __name__=="__main__":
    main()
