# SPDX-License-Identifier: Apache-2.0
"""Independent NumPy reference for shells/star14_30.npz, 7 up then 7 down in bohr."""
import argparse
from collections import defaultdict
import hashlib
import importlib.util
from itertools import product
import json
from pathlib import Path

import numpy as np

RS, N, UP = 30., 14, 7
L = (4*np.pi*N/3)**(1/3)
K = 2*np.pi/L
SIG = np.repeat([1., -1.], UP)
SPIN = np.outer(SIG, SIG)
SAME = SPIN == 1.
OTHER = ~np.eye(N, dtype=bool)
UNIT = np.eye(3)
RANGES = np.array([.48, .68, .95, 1.35])
SIZES = dict(base=36, field=57, node=23, node_ext=6, bisp=28, bisp_css=46,
             quad=4, shell_mu=2, shell_w=2, star_mu=22, star_w=22)
CELL = dict(model="HEG3D", lattice="sc",
            params=dict(N_up=UP, N_dn=UP, rs=30, twist="Gamma"))
# Both signs included. Sorting is only for the scalar coefficient bins.
G = np.array([g for g in product(range(-3,4),repeat=3) if 0 < sum(x*x for x in g) <= 13])
M = np.sum(G*G, axis=1)
SHELLS = sorted(set(M))
IMAGES = np.array(list(product(range(-1,2),repeat=3)))


def weights(path):
    with np.load(path, allow_pickle=False) as z:
        p = dict(z)
    if set(p) != set(SIZES):
        raise ValueError("Wrong checkpoint keys")
    for k,n in SIZES.items():
        v = p[k]
        if v.dtype != np.float64 or v.shape != (n,) or not np.isfinite(v).all():
            raise ValueError("Bad parameter "+k)
    return p


def triangle_table(css):
    # Use the lexicographic sequence of signed wavevector triples. For css
    # the charge leg is distinguished and only the two spin legs can swap.
    ids = np.flatnonzero(M <= (6 if css else 8))
    where = {tuple(G[i]):i for i in ids}
    groups = defaultdict(list)
    for i,j in product(ids,repeat=2):
        k = where.get(tuple(-G[i]-G[j]))
        if k is None or k < j or (not css and i > j):
            continue
        key = ((M[i], *sorted((M[j],M[k]))) if css else tuple(sorted((M[i],M[j],M[k]))))
        groups[key].append((i,j,k))
    parts = [groups[k] for k in sorted(groups)]
    counts = np.array([len(v) for v in parts])
    if len(parts) != (46 if css else 28):
        raise ValueError("Triangle labels")
    return np.vstack(parts).T, np.cumsum(counts)-counts, counts


TRIANGLES = [triangle_table(css) for css in (False,True)]


def geometry(dx):
    # Compute 1-cos using half angles. The returned radius variable has
    # small-distance limit |dx|^2/2.
    a = 2*np.sin(K*dx/2)**2
    t = (a*(1+a*(1/6+2*a/45))).sum(-1)/K**2
    u = np.sin(K*dx)*(1+a*(1/3+2*a/15))/K
    return t, u


def radial(x, p):
    delta = x[:,None]-x[None,:]
    dx = delta-L*np.rint(delta/L)
    r = np.linalg.norm(dx,axis=2)*RS
    R = RS*L/2
    taper = np.minimum(0.,r-R)**3 * OTHER
    block = p["base"][:32].reshape(4,8)
    def poly(i):
        a = block[i]
        if i < 2:
            slope = (.25, .5)[i]
            a = np.insert(a,1,(3*a[0]-slope/R**2)/R)
        return taper*np.polynomial.polynomial.polyval(r,a)
    pair = np.where(SAME,poly(0),poly(1))
    eta = np.where(SAME,poly(2),poly(3))
    return np.triu(pair,1).sum(), eta[:,:,None]*dx, geometry(delta)


def traceless(u):
    return u[..., :,None]*u[...,None,:] - (u*u).sum(-1)[...,None,None]*UNIT/3


def local_move(t, u, radii, coeff):
    f = np.exp(-t[:,:,None]/radii**2)
    like, unlike = np.asarray(coeff).reshape(-1,2).T
    return np.einsum("ij,ijd->id",np.where(SAME,f@like,f@unlike),u)


def backflow(x, z, t, u, phases, p):
    c = p["node"]
    first = x + z.sum(1)
    y = first + (z*np.where(SAME,c[0],c[1])[:,:,None]).sum(1)
    y += local_move(t,u,RANGES,c[2:10])
    y += local_move(*geometry(first[:,None]-first[None,:]),RANGES[1:3],c[10:14])
    # Full-star pairwise sine currents. Opposite reciprocal vectors give
    # identical vector increments, hence the factor 1/2.
    ext = p["node_ext"].reshape(2,3)
    for n, a, b in zip((1,2,3,5), [c[17],*ext[0]], [c[18],*ext[1]]):
        m = M == n
        Z = phases[:,m]
        currents = (Z[:,None]*Z[None,:].conj()).imag
        y += .5*K*np.einsum("ij,ijg,gd->id",a*SPIN+b,currents,G[m])
    # Distinct neighbor quadrupole flow. The two endpoint contractions
    # give equal and opposite contributions on an unordered bond.
    for width, coef in zip(RANGES[2:],p["quad"].reshape(2,2)):
        q = u*np.exp(-.5*t/width**2)[:,:,None]
        edge = traceless(q)
        for coeff, s in zip(coef,(np.ones_like(SPIN),SPIN)):
            tensor = edge*s[...,None,None]
            cavity = tensor.sum(1)[:,None]-tensor
            y += coeff*np.einsum("ijab,ijb->ia",cavity+cavity.swapaxes(0,1),q*s[...,None])
    return y


def pair_matrix(y, phases, p):
    # Full complex basis, including the zero and negative orbitals.
    c = p["node"]
    labels = np.vstack(([0,0,0],G[M<=4]))
    sq = (labels**2).sum(1)
    phi = np.exp(1j*K*(y@labels.T))
    low = sq <= 1
    Q = labels[low]
    A = G[M<=4]
    cost = ((A[:,None]+Q[None,:])**2).sum(-1)
    gauss = np.exp(-.06*K**2*(A*A).sum(1))
    resolvent = gauss[:,None]/(.4+.5*K**2*(cost-sq[low]))
    virtual = cost > 1
    transverse = virtual & (((A*A).sum(1)[:,None] == 1) & (A@Q.T == 0))
    Z = phases[:,M<=4]
    pair = (Z[:,None]*Z[None,:].conj())*OTHER[:,:,None]
    charge = pair.sum(1)
    spin = np.einsum("ijg,ij->ig",pair,SPIN)
    dress = (charge @ (resolvent*(c[19]+c[20]*virtual)+c[22]*transverse) +
             spin @ (c[21]*resolvent*virtual))
    phi[:,low] *= 1+dress
    w = np.r_[1.,1.,c[14:17]][sq]
    matrix = (phi[:UP]*w) @ phi[UP:].conj().T
    if abs(matrix.imag).max() > 1.e-10:
        raise ArithmeticError("Non-real paired kernel")
    return matrix.real


def moments(t, u):
    # Use explicit neighbor Gram matrices and omit j == k terms. The
    # off-diagonal channel includes both orderings of (like, unlike).
    out = []
    T = traceless(u).reshape(N,N,9)
    for width in RANGES:
        w = np.exp(-t/width**2)*OTHER
        ab = np.stack([w*SAME, w*~SAME],axis=1)
        out.extend(ab.sum(axis=(0,2))*.5)
        for vec in (u,T):
            dot = (vec@vec.swapaxes(1,2))*OTHER
            reduced = (ab@dot@ab.swapaxes(1,2)).sum(0)
            out.extend((reduced[0,0],reduced[1,1],reduced[0,1]+reduced[1,0]))
    return np.asarray(out)


def fourier(phases, t, u, p):
    charge = phases.sum(0)
    spin = SIG@phases
    # The packaged evaluator takes one representative per +/- pair.
    power = np.stack([abs(charge)**2-N, abs(spin)**2-N])
    bins = np.stack([power[:,M == n].sum(1)*.5 for n in SHELLS],axis=1)
    def triangles(z, table):
        (i,j,k), first, count = table
        products = (charge[i]*z[j]*z[k]).real
        return np.add.reduceat(products,first)/count
    uncapped = bins[0,:4] @ p["base"][32:]
    val = (np.r_[moments(t,u),bins.ravel(),1.]@p["field"] +
           triangles(charge,TRIANGLES[0])@p["bisp"] +
           triangles(spin,TRIANGLES[1])@p["bisp_css"])
    return uncapped, val, val/np.hypot(1.,(val/6)**3)**(1/3)


def shell(x, scale, cutoff, width):
    # Resolve all intersecting images and accumulate by particle. This
    # prevents a repeated image of a particle becoming another neighbor.
    d = x[:,None]-x[None,:]
    d -= L*np.rint(d/L)
    R = d[:,:,None] + L*IMAGES
    dist = np.linalg.norm(R,axis=3)
    v = np.clip((cutoff-dist)/width,0.,1.)
    y = (dist/scale)**2
    a = (y*np.exp(1-y))**3 * v**3*(10+v*(6*v-15))
    unit = R/np.where(dist > 0,dist,1.)[...,None]
    w = a.sum(2)
    b = np.einsum("ijk,ijkd->ijd",a,unit)
    T = np.sqrt(1.5)*np.einsum("ijk,ijkab->ijab",a,traceless(unit)).reshape(N,N,9)
    # For each ordered pair j != k sum over a distinct spectator or two
    # ordered, mutually distinct spectators remaining after j,k are removed.
    def spectators(v):
        return v.sum(1)[:,None,None]-v[:,:,None]-v[:,None,:]
    one = spectators(w)
    two = one**2-spectators(w*w)
    signed = spectators(w*SPIN)
    sign_pair = SPIN[:,:,None]*SPIN[:,None,:]
    def gram(h):
        return (h@h.swapaxes(1,2))*OTHER
    def pair(A,B):
        return np.einsum("ijk,ijk->",A,B)
    a0,a1,a2 = (gram(h) for h in (w[:,:,None],b,T))
    return np.array([pair(h,one) for h in (a0,a1,a2)] +
                    [pair(h*sign_pair,signed) for h in (a0,a1,a2)] +
                    [pair(a1,signed),pair(a0,two),pair(a1,two),
                     pair(a1*sign_pair,one),pair(a2*sign_pair,one)])


def evaluate(p, row):
    """Return sign, log magnitude and component diagnostics for one bohr input."""
    x = np.asarray(row,dtype=np.float64).reshape(N,3)/RS
    phases = np.exp(1j*K*(x@G.T))
    jastrow,z,(t,u) = radial(x,p)
    y = backflow(x,z,t,u,phases,p)
    mat = pair_matrix(y,phases,p)
    sign, logdet = np.linalg.slogdet(mat)
    if sign == 0:
        raise ArithmeticError("Node in reference table")
    free, latent, limited = fourier(phases,t,u,p)
    a = np.sqrt(2*np.pi/np.sqrt(3.))
    h = np.sqrt(3.)/2*(8*np.pi/3)**(1/3)
    broad = shell(x,a,3.3,1.)
    tight = shell(x,h,2.4,2.4-h)
    v = (broad[:2]-p["shell_mu"])@p["shell_w"]
    old = np.log(np.hypot(1+v,v))
    r = (np.r_[broad,tight]-p["star_mu"])@p["star_w"]
    new = np.arcsinh(r)+(r/np.hypot(1.,r))**3/6.
    det = logdet-(UP-1)*np.log(2.)
    terms = dict(pair=jastrow,det=det,power=free,limited=limited,shell=old,star=new)
    magnitude = sum(terms.values())
    if not np.isfinite(magnitude):
        raise ArithmeticError("Nonfinite log magnitude")
    return sign,magnitude,dict(**terms,latent=latent,condition=np.linalg.cond(mat))


def logpsi(p, x):
    """Flattened bohr input for an arbitrary batch, negative phase +pi."""
    rows = np.asarray(x,dtype=np.float64).reshape(-1,N*3)
    return np.array([complex(u,np.pi if s < 0 else 0.) for s,u,_ in
                     (evaluate(p,row) for row in rows)],dtype=np.complex128)


def probes(seed):
    # Four independent input cells. No amplitude-dependent filtering.
    rng = np.random.Generator(np.random.PCG64DXSM(seed))
    x = rng.random((4,N,3))
    transforms = {"input":x}
    signs = {}
    for name,i,j in (("swapUp",0,4),("swapDown",8,13)):
        y = x.copy()
        y[:,[i,j]] = y[:,[j,i]]
        transforms[name] = y
        signs[name] = -1
    transforms["spinFlip"] = np.roll(x, UP, axis=1)
    transforms["wrap"] = x + rng.integers(-2,3,size=x.shape)
    transforms["translate"] = (x+np.array([.413,.147,.691]))%1
    transforms["cubic"] = (1-x[:,:,::-1])%1
    signs.update(spinFlip=1,wrap=1,translate=1,cubic=1)
    logj = {}
    for c in (.98,.9,.7,.5):
        name = f"global{c:g}"
        transforms[name] = .5+c*(x-.5)
        logj[name] = 3*N*np.log(c)
    for k in (1,UP):
        for c in (.5,.1):
            name = f"pair0to{k}x{c:g}"
            y = x.copy()
            dx = x[:,0]-x[:,k]
            y[:,0] = (x[:,k]+c*(dx-np.rint(dx)))%1
            transforms[name] = y
            logj[name] = 3*np.log(c)
    rows = np.concatenate(list(transforms.values()))*(L*RS)
    return rows.reshape(len(rows),3*N),list(transforms),signs,logj


def compare(path, p, x, expected):
    # Optional comparison. Never use these values when computing the reference.
    spec = importlib.util.spec_from_file_location("candidate14",path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    fn = module.make(CELL)
    pairs = np.asarray([fn(p,row) for row in x])
    if not np.isfinite(pairs).all() or not (abs(pairs[:,0]) == 1.).all():
        raise ValueError("Bad packaged sign or magnitude")
    error = abs(pairs[:,1]-expected.real)
    phase = abs(np.angle(np.exp(1j*(np.where(pairs[:,0] < 0,np.pi,0.)-expected.imag))))
    mismatches = np.flatnonzero(phase > 1.e-6)
    return dict(source=str(path), sourceSHA256=digest(path),
                maxAbsDLogAbs=error.max(), maxAbsDPhase=phase.max(),
                worstMagnitudeRow=int(np.argmax(error)), phaseMismatchRows=mismatches,
                globalSign=(-1 if len(mismatches) == len(x) else (1 if not len(mismatches) else None)),
                passed=bool(error.max() < 1.e-6 and phase.max() < 1.e-6))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(params, configs, report, seed, candidate):
    p = weights(params)
    x, labels, signs, logj = probes(seed)
    rows = [evaluate(p,row) for row in x]
    a,b,parts = zip(*rows)
    values = np.asarray(b) + 1j*np.where(np.asarray(a) < 0,np.pi,0.)
    if values.shape != (len(x),) or values.dtype != np.complex128:
        raise ValueError("Unexpected output shape")
    groups = dict(zip(labels, values.reshape(len(labels),-1), strict=True))
    base = groups["input"]
    controls = {}
    for name, sign in signs.items():
        d = groups[name]-base
        phase = abs(np.angle(sign*np.exp(1j*d.imag)))
        controls[name] = dict(logAbs=abs(d.real).max(), phase=phase.max())
    compression = {}
    for name, jac in logj.items():
        change = groups[name].real-base.real
        compression[name] = dict(logJacobian=jac, logAbsDelta=change,
                                 logWeightRatio=2*change+jac)
    ok = all(max(r.values()) < 1.e-6 for r in controls.values())
    summary = dict(instance="HEG3D/sc_14_P_7_7_30", seed=seed, weights=str(params),
                   weightsSHA256=digest(params), referenceSHA256=digest(Path(__file__)),
                   units="bohr", length=L*RS, ordering="7 up, 7 down", count=len(x),
                   blockRows=len(base), blockOrder=labels, negative=int((np.array(a)<0).sum()),
                   controls=controls, compression=compression,
                   ranges={k:[min(z[k] for z in parts),max(z[k] for z in parts)] for k in parts[0]})
    if candidate:
        summary["comparison"] = compare(candidate,p,x,values)
        ok = ok and summary["comparison"]["passed"]
    if configs.suffix != ".npz" or report.suffix != ".json":
        raise ValueError("Expected --configs FILE.npz --report FILE.json")
    if configs.resolve() == params.resolve():
        raise ValueError("Refusing to overwrite checkpoint")
    configs.parent.mkdir(parents=True, exist_ok=True)
    report.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(configs,x=x,logpsi=values)
    with np.load(configs,allow_pickle=False) as f:
        np.testing.assert_array_equal(f["logpsi"],values)
        np.testing.assert_array_equal(f["x"],x)
    summary.update(configsSHA256=digest(configs), passed=ok)
    report.write_text(json.dumps(summary,indent=1,allow_nan=False,default=lambda z:z.tolist())+"\n")
    print(configs,"n",len(x),"negative",summary["negative"],"controls OK",ok,
          summary.get("comparison", {}),flush=True)
    if not ok:
        raise SystemExit("Check control report "+str(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--params",type=Path,default=Path("shells/star14_30.npz"))
    parser.add_argument("--configs",type=Path,default=Path("starpair/reference14.npz"))
    parser.add_argument("--report",type=Path,default=Path("starpair/reference14.json"))
    parser.add_argument("--seed",type=int,default=147730)
    parser.add_argument("--compare",type=Path)
    arg = parser.parse_args()
    generate(arg.params,arg.configs,arg.report,arg.seed,arg.compare)
