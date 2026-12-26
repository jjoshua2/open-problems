"""Pinned Gamma 91/40 training proposal. No projection or sampling."""
import argparse
from copy import copy
import hashlib
import math
from pathlib import Path
import resource
import time

import numpy as np

from common import lib
from crystal91 import Crystal91
from flex import (AMP_H, NODE_H, GATES, SCALAR, basis, check_spin, derivative,
                  force, radial, require, window)
from gram import gram
from plane import data, out

N = 91
AMP = SCALAR + [40]
NA = len(AMP)
SCALAR_LIB = Path("work/gamma91/scalar91.so")


def constraints(p):
    check_spin(p)
    require(p[99] == N and (p[101:104] == 0).all(), "Expected all-up Gamma")
    require(np.isfinite(p).all() and p[0] > 0 and p[40] > 0, "Width or dipole scale")
    require(0 < p[100] < 6, "Invalid polynomial range")


def directions(s, fourier):
    # Native scalar, Fourier amplitude, then moving nodes. p[10:19] adds to
    # p[1:10] in the all-up kernel. Only vary the latter.
    names, rows = basis(s.p, "polar")
    k = len(SCALAR)
    require(names[:k] == [f"p{i}" for i in SCALAR], "Scalar basis changed")
    funcs = list(s.basis.names) if fourier else []
    ns = NA + len(funcs)
    names = names[:k] + ["p40"] + funcs + names[k:]
    mat = np.zeros((len(names), len(s.p)))
    mat[:k], mat[k,40], mat[ns:] = rows[:k], 1., rows[k:]
    return names, mat, ns


def load_bank(key, stride):
    d = data(key)
    require(d["valid"] and d["name"] == key and (d["spin"], d["n"], d["rs"]) ==
            ("polar", N, 40), "Wrong input metadata")
    fit = d.get("fit")
    require(d.get("twist","Gamma") == "Gamma" and d.get("tw",0) == 0, "Wrong boundary")
    if fit:
        sha = hashlib.sha256(Path("day/data",fit+".json").read_bytes()).hexdigest()
        require(sha == d.get("modelSHA256",sha), "Stale parent")
    s = Crystal91(fit)
    constraints(s.p)
    np.testing.assert_array_equal(s.p, d["p"])
    np.testing.assert_allclose(s.K, 5.e5/(N*40**2), atol=1.e-14, rtol=0.)
    with np.load(Path("work/day", key+".npz"), allow_pickle=False) as bank:
        X, Y = bank["x"], bank["rows"]
    m, l = d["chainCount"], d["count"]
    require(m >= 4 and X.shape == (m,l,N,2) and Y.shape == (m,l,8), "Shape or chain count")
    require(all(a.dtype == np.float64 and np.isfinite(a).all() for a in (X,Y)), "Invalid bank")
    require((Y[:,:,0] == 1).all() and np.array_equal(Y[:,:,1],Y[:,:,4])
            and np.array_equal(Y[:,:,3],Y[:,:,5]), "Expected pinned samples")
    if "chainIDs" in d:
        check = [hashlib.sha256(np.ascontiguousarray(a)).hexdigest() for a in X]
        require(len(set(check)) == m and check == d["chainIDs"], "Repeated or stale chain")
    changes = np.count_nonzero(np.diff(Y[:,:,1], axis=1), axis=1)
    require(changes.min() > .2*l, "Inspect chain motion before fitting")
    stride = stride or max(1, math.ceil(m*l/8192))
    require(stride > 0 and l//stride >= 8, "Not enough observations per chain")
    start = np.arange(m)*stride//m
    idx = (np.arange(m)[:,None], start[:,None] + stride*np.arange(l//stride))
    x = X[idx].reshape(-1,N,2)
    y = Y[idx]
    e = y[:,:,1]
    q = (y[:,:,2]-y[:,:,3])/s.K
    require(q.min() > 0, "Inconsistent kinetic balance columns")
    info = dict(train=key, parent=fit, parentSHA=sha if fit else None,
                seed=d.get("seed"), stride=stride, shape=e.shape,
                trainingMean=e.mean(), trainingStd=e.std(), minMoves=changes.min(),
                subsetSHA=hashlib.sha256(x.tobytes()+y.tobytes()).hexdigest())
    return s, x, e, q, info


def tangents(s, a, x, mat, ns, scale=1.):
    ref = s.ev_native(x)
    require((ref[:,1] != 0).all(), "Parent node in training frames")
    v = np.empty((len(x),len(mat),1+2*N))
    for j in range(NA):
        v[:,j] = derivative(a,x,mat[j],h=AMP_H*scale)
    if ns > NA:
        f = s.basis.ev(x)
        v[:,NA:ns,0] = f[:,:,0]
        v[:,NA:ns,1:] = f[:,:,2:]
    for j in range(ns, len(mat)):
        v[:,j] = derivative(s,x,mat[j],ref,h=NODE_H*scale)
    require(np.isfinite(v).all(), "Nonfinite tangents")
    return v


def audit(s, a, x, e, q, mat, ns):
    # Probe both ordinary and moderately high scores. Check scalar-only
    # derivatives against mixed directions with the actual determinant.
    ranks = np.r_[np.linspace(.05,.2,6),np.linspace(.9,.98,6)]
    ids = np.argsort(q.ravel())[(ranks*(len(x)-1)).astype(int)]
    z = x[ids]
    u = s.ev(z,2)
    err = abs(s.kinetic(u)+u[:,4]-e.ravel()[ids]).max()
    require(err < 1.e-5, "Stale model or bank")
    np.testing.assert_allclose((u[:,5:]**2).sum(1), q.ravel()[ids], rtol=1.e-8, atol=1.e-6)
    ordinary = tangents(s,a,z,mat,ns)
    half = tangents(s,a,z,mat,ns,.5)
    diff = abs(ordinary-half)/(1+abs(half))
    info = dict(maxEnergyError=err, qOverN=q.ravel()[ids]/N,
                halfStep=[diff[:6].max(),diff[6:].max()])
    rng = np.random.default_rng(9140)
    ref = s.ev_native(z)
    for name, sl in [("native",slice(0,NA)), ("fourier",slice(NA,ns)), ("nodes",slice(ns,None))]:
        if len(mat[sl]) == 0:
            continue
        r = rng.normal(size=len(mat[sl]))
        r /= np.linalg.norm(r)
        if name == "fourier":
            f = s.basis.ev(z, r)
            true = np.c_[f[:,0], f[:,2:]]
        else:
            true = derivative(s,z,r@mat[sl],ref,h=2.e-6)
        estimate = np.einsum("j,ijk->ik",r,ordinary[:,sl])
        discrepancy = abs(estimate-true)/(1+abs(true))
        info[name] = [discrepancy[:6].max(),discrepancy[6:].max()]
        require(max(info[name]) < 4.e-4, "Bad "+name+" columns "+str(info[name]))
    require(diff.max() < 4.e-4, "Finite-difference instability")
    return info


def collect(s, x, e, q, mat, ns, cutoff):
    a = copy(s)
    a.p = s.p.copy()
    if SCALAR_LIB.exists():
        lib(a, str(SCALAR_LIB))
    test = audit(s,a,x,e,q,mat,ns)
    print("checked", test, flush=True)
    v = np.empty((len(x),len(mat)))
    G = np.zeros((len(mat),)*2)
    taper = np.minimum(1.,cutoff*N/q)
    chunk = min(192,max(16,48000//len(mat)))
    tick = time.monotonic()
    for start in range(0,len(x),chunk):
        sl = slice(start,start+chunk)
        cols = tangents(s,a,x[sl],mat,ns)
        v[sl] = cols[:,:,0]
        grad = cols[:,:,1:]
        grad[:,ns:] *= taper.ravel()[sl,None,None]
        if Path("work/day/gram.so").exists():
            G += gram(grad)
        else:
            g = grad.transpose(1,0,2).reshape(len(mat),-1)
            G += g @ g.T
        if not start:
            print("first batch", len(cols), "of", len(x), "seconds", time.monotonic()-tick,
                  flush=True)
    G *= s.K/len(x)
    chains = np.column_stack((force(v[:,:ns],e,1.), force(v[:,ns:],e,window(taper))))
    raw = force(v[:,ns:],e,1.).mean(0)
    info = dict(audit=test, scalarKernel=SCALAR_LIB.exists(), cutoff=cutoff,
                taperedFraction=(taper<1).mean(), maxQoverN=q.max()/N)
    return v, G, chains, raw, info


def solve(p, mat, ns, v, G, chains, ridge, plain):
    R = np.eye(len(mat))
    avg = v.mean(0)
    for offset, lo, hi in GATES:
        k = AMP.index(offset)
        sel = [j for j,i in enumerate(AMP) if lo <= i < hi]
        if abs(avg[k]) > 1.e-12:
            R[k,sel] = -avg[sel]/avg[k]
    H = R.T @ G @ R
    # Weak native prior stabilizes saturated gates. Measure radial
    # polynomial changes in normalized Bernstein coefficients.
    units = np.maximum(1.,abs(p))
    units[[39,72,98]] *= .3
    units[[0,40]] = [.25*p[0], .3*p[40]]
    units[95:98] = .1
    prior = mat.T/units[:,None]
    prior[73:89] = 0.
    P = prior.T @ prior
    P[-7:,-7:] += 100.*np.eye(7)
    H += .01*(R.T @ P @ R)
    scale = np.sqrt(np.maximum(H.diagonal(),1.e-12))
    damp = np.r_[np.full(NA,ridge),np.full(ns-NA,2*ridge),np.full(len(mat)-ns,2*ridge)]
    M = (H+H.T)/2/np.outer(scale,scale) + np.diag(damp)
    # Later columns include the compensating earlier coordinates.
    L = np.linalg.cholesky(M)
    Q = np.linalg.solve(L,(R/scale).T).T
    pieces, stats = {}, {}
    for name, sl, floor in (("native",slice(0,NA),.15),
                            ("fourier",slice(NA,ns),.05),
                            ("nodes",slice(ns,None),.10)):
        q = Q[:,sl]
        if not q.shape[1]:
            continue
        z = chains @ q
        f = z.mean(0)
        power = f@f
        noise = z.var(0,ddof=1).sum()/len(z)
        shrink = 1. if plain else max(floor,1-noise/max(power,1.e-20))
        pieces[name] = -shrink*(q @ f)
        stats[name] = dict(power=power, noise=noise, shrink=shrink,
                           oddEven=z[::2].mean(0)@z[1::2].mean(0))
    amp = pieces["native"] + pieces.get("fourier",0.)
    require(np.max(abs(amp[ns:])) < 1.e-12, "Unexpected amplitude-node mixing")
    amp[ns:] = 0.
    return amp+pieces["nodes"], amp, stats


def limit_step(step, v, mat, p, rate, limit):
    delta = step @ mat
    require(abs(delta[74]*p[100]-3*delta[73]) < 1.e-9, "Changed flow slope")
    flow = radial(delta,p[100])
    bounds = [rate,limit/max(np.std(v@step),1.e-15),.1/max(flow[0],1.e-15),
              .18/max(flow[1],1.e-15)]
    for j in (0,39,40,72,98):
        cap = .2*p[j] if j in (0,40) else .3*max(1.,abs(p[j]))
        bounds.append(cap/max(abs(delta[j]),1.e-15))
    return min(bounds)


def model(s, mat, ns, step):
    p = s.p + step@mat
    constraints(p)
    w = s.w.copy()
    if ns > NA:
        w += step[NA:ns]
    return dict(params=p,w=w,spin="polar",n=N,rs=40,tw=0,twist="Gamma",
                names=s.basis.names,basis=dict(mesh=s.basis.mesh,cut=s.basis.cut))


def probe(obj, x, ref, tangent):
    new = Crystal91(obj)
    z = new.ev(x)
    require(np.isfinite(z).all() and (abs(z[:,1]) == 1).all(), "Singular probe")
    log = z[:,0] - ref[:,0]
    u = np.exp(2*(log-log.max()))
    return dict(draws=len(log), sd=log.std(), nonlinearSD=(log-tangent).std(),
                ESS=u.mean()**2/(u@u/len(u)), maxWeight=u.max()/u.mean(),
                flips=int(np.count_nonzero(z[:,1] != ref[:,1])))


def train(key, tag, stride=None, fourier=False, half=None, amp=None, ridge=.085,
          rate=.72, limit=.24, cutoff=8., plain=False):
    started = time.monotonic()
    tags = [z for z in [tag,half,amp] if z is not None]
    require(len(tags) == len(set(tags)) and all(t and t == Path(t).name and
            not Path("day/data",t+".json").exists() for t in tags), "Choose fresh model names")
    require(min(rate,ridge,limit,cutoff) > 0, "Check trust and damping parameters")
    s, x, e, q, info = load_bank(key,stride)
    names, mat, ns = directions(s,fourier)
    v, G, chains, raw, tests = collect(s,x,e,q,mat,ns,cutoff)
    full, scalar, groups = solve(s.p,mat,ns,v,G,chains,ridge,plain)
    info.update(**tests, ridge=ridge, rate=rate, limit=limit, plain=plain,
                fourier=fourier, groups=groups, native=names[:NA]+names[ns:])
    ids = np.linspace(0,len(x)-1,min(len(x),768),dtype=int)
    ref = s.ev(x[ids])
    outputs = {}

    def propose(name, delta, kind, exact=False):
        fac = 1. if exact else limit_step(delta,v,mat,s.p,rate,limit)
        probes = []
        for _ in range(6):
            step = fac*delta
            trial = model(s,mat,ns,step)
            screen = probe(trial,x[ids],ref,v[ids]@step)
            probes.append(dict(factor=fac,**screen))
            if exact or (screen["ESS"] >= .65 and screen["maxWeight"] < 16.
                         and screen["nonlinearSD"] <= .12):
                break
            fac *= .5
        else:
            raise ValueError(("Nonlinear update",probes))
        cost = step@G@step
        gain = -2*(chains@step)-cost
        trial.update(train=key, parent=info["parent"], optimization=dict(
            **info, kind=kind, effectiveRate=fac, probes=probes,
            nativeStep=np.r_[step[:NA],step[ns:]], logSD=(v@step).std(),
            gainProxy=gain.mean(), gainProxyByChain=gain,
            gainRawForce=gain.mean()-2*((raw-chains[:,ns:].mean(0))@step[ns:]),
            linearSE=gain.std(ddof=1)/np.sqrt(len(gain)), kineticPrice=cost,
            radialChange=radial(step@mat,s.p[100])))
        outputs[name] = trial
        return step

    step = propose(tag,full,"joint")
    if half:
        propose(half,step/2,"halfJoint",exact=True)
    if amp:
        propose(amp,scalar,"amplitude")
    for name, row in outputs.items():
        z = row["optimization"]
        z.update(seconds=time.monotonic()-started, peakKiB=resource.getrusage(0).ru_maxrss)
        out(name,row)
        print(name,"gain proxy",z["gainProxy"],"SD",z["logSD"],"probe",z["probes"][-1],
              "seconds",z["seconds"],flush=True)
    return outputs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key")
    parser.add_argument("tag")
    parser.add_argument("--stride",type=int)
    parser.add_argument("--half")
    parser.add_argument("--amp")
    parser.add_argument("--fourier",action="store_true")
    parser.add_argument("--plain",action="store_true")
    parser.add_argument("--ridge",type=float,default=.085)
    parser.add_argument("--rate",type=float,default=.72)
    parser.add_argument("--limit",type=float,default=.24)
    parser.add_argument("--cutoff",type=float,default=8.)
    train(**vars(parser.parse_args()))
