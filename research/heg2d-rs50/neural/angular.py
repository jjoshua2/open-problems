# SPDX-License-Identifier: Apache-2.0
"""Angular Jastrow fit and independent same-node measurements using bf2 samples."""
import argparse
import json
from pathlib import Path
import time
import joint
import train_backflow as tr
import bf_features as bf
import nodebase as nb
import neural as nn
import baseline as b
import numpy as np
from numba import njit, prange

I,J = np.triu_indices(6)
P = len(I)
DEN = 2*b.L*b.L*b.N
TRAIN = 102743
TEST = (609183, 327048)


@njit(cache=True)
def basis(v,vj,vl):
    # F_cd = N sum_i v_ic dot v_id, with 21 unique channel pairs.
    f,grad,lap = np.zeros(P),np.zeros((P,52)),np.zeros(P)
    for k in range(P):
        c,d = I[k],J[k]
        for i in range(26):
            for a in range(2):
                u,z = v[i,c,a],v[i,d,a]
                gu,gz = vj[i,c,a],vj[i,d,a]
                f[k] += u*z
                lap[k] += u*vl[i,d,a]+z*vl[i,c,a]+2*np.dot(gu,gz)
                for j in range(52):
                    grad[k,j] += u*gz[j]+z*gu[j]
    return 26*f,26*grad,26*lap


@njit(cache=True)
def observables(x,state):
    u,c,p,w,bb,a,bc = state
    kin,_,g,_ = nb.kinetic_with_grad(x,u,c,p,bc)
    gg,ll,_ = nn.corr_derivs(x,w,bb,a)
    E = kin+b.potential(x)/(b.L*26)-(ll+2*np.dot(g,gg)+np.dot(gg,gg))/DEN
    _,_,_,v,_,vj,vl = bf.all_derivatives(x,bc)
    f,grad,lap = basis(v,vj,vl)
    # With R=theta.F, new local energy = E + A.theta - theta.K.theta.
    return E,f,-(lap+2*(grad@(g+gg)))/DEN,(grad@grad.T)/DEN


@njit(cache=True,parallel=True)
def sample(seeds,starts,state,burn,ns,thin):
    E = np.empty((len(seeds),ns))
    F = np.empty((len(seeds),ns,P))
    A = np.empty_like(F)
    K = np.empty((len(seeds),ns,P,P))
    acc = np.zeros(len(seeds))
    for ch in prange(len(seeds)):
        np.random.seed(seeds[ch])
        x = starts[ch].copy()
        log = tr.logamp(x,*state)
        step,warm,ok = .0064,0,0
        for k in range(burn+ns*thin):
            y = (x+np.random.normal(0.,step,(26,2))) % 1.
            prop = tr.logamp(y,*state)
            if np.log(np.random.random()) < 2*(prop-log):
                x,log = y,prop
                if k < burn:
                    warm += 1
                else:
                    ok += 1
            if k < burn and (k+1)%200 == 0:
                step *= np.exp(.25*(warm/200-.5))
                warm = 0
            if k >= burn and (k-burn+1)%thin == 0:
                j = (k-burn)//thin
                e,f,l,q = observables(x,state)
                E[ch,j],F[ch,j],A[ch,j],K[ch,j] = e,f,l,q
        acc[ch] = ok/(ns*thin)
    return E,F,A,K,acc


def fit(E,F,K):
    # The integration-by-parts estimator uses E0 + |grad R|^2/DEN under the new density.
    # Linearize the E0 term and damp the gradient penalty for a single bounded update.
    Z = F.reshape(-1,P)
    Z = Z-Z.mean(0)
    cov = Z.T@Z/len(Z)
    force = Z.T@(E.ravel()-E.mean())/len(Z)
    H = K.mean((0,1)) + 3e-5*cov + 1e-5*np.diag(cov.diagonal())
    d = -np.linalg.solve(H,force)
    return d*min(1.,.12/max(np.sqrt(d@cov@d),1e-14))


def compare(E,F,A,K,d):
    logratio = 2*(F@d)
    w = np.exp(logratio-logratio.max())
    w /= w.mean()
    q = np.einsum('i,abij,j->ab',d,K,d)
    local = E + A@d - q
    def estimate(new):
        m = (w*new).mean()
        stats = b.stats(w*(new-m)-(E-E.mean()))
        return dict(delta=m-E.mean(),sem=stats["sem"],chain_sem=stats["chain_sem"],
                    block_sem=stats["block_sem"],candidate=m,candidate_sem=b.stats(w*(new-m))["sem"])
    report = dict(reference=E.mean(),reference_sem=b.stats(E)["sem"],
                  local=estimate(local),integration_by_parts=estimate(E+q),
                  overlap=1/(w*w).mean(),max_weight=w.max())
    return report,np.stack([E,local,w,E+q],axis=-1)


def run(seed):
    start = time.monotonic()
    state = joint.reference()
    rng = np.random.default_rng(seed)
    chains,ns = (40,640) if seed==TRAIN else (32,512)
    E,F,A,K,acc = sample(rng.integers(1,2**31-1,chains),rng.random((chains,26,2)),
                         tuple(state.values()),16000,ns,26)
    if not all(np.isfinite(x).all() for x in (E,F,A,K,acc)):
        raise ValueError("Nonfinite observations")
    report = dict(seed=seed,chains=chains,samples=ns,acceptance=acc.mean(),burn=16000,thin=26)
    if seed==TRAIN:
        d = fit(E,F,K)
        report.update(theta=d.tolist(),training_log_std=(F@d).std())
        np.savez_compressed("angular.npz",**state,theta=d)
    else:
        candidate = joint.load("angular.npz")
        for key in state:
            np.testing.assert_array_equal(state[key],candidate[key])
        d = np.load("angular.npz",allow_pickle=False)["theta"]
        results,raw = compare(E,F,A,K,d)
        report.update(results)
        np.savez_compressed(f"angle_{seed}.npz",values=raw,acceptance=acc)
    report["elapsed"] = time.monotonic()-start
    output = json.dumps(report,indent=2,allow_nan=False)
    Path(f"angle_{seed}.json").write_text(output+"\n")
    print(output)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("seed",type=int,choices=(TRAIN,*TEST))
    run(parser.parse_args().seed)
