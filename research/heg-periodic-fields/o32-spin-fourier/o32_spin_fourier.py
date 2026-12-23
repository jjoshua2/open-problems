"""O-32: spin Fourier block retest on optimized undamped BCC54/rs90 state.

State: exact-singlet pencil + backflow + density correlations (iter2),
direct 20-chain bank in ~/workspace/qmbl-pencil-iter2 (rows 0..26 up).
Two forms, per reciprocal shell s=|n|^2:
  Sz form (diagonal, breaks S):  exp(sum_s c_s F_s),
    F_s = (1/(N n_q)) sum_q |sum_i (s_i/2) e^{i q.x_i}|^2
    -> exact paired reweighting (E_L(c) quadratic in c, analytic grad/lap).
  Invariant form (operator, preserves S=0): exp(sum_s c_s A_s),
    A_s = (1/(N n_q)) sum_q |S(q)|^2,  S(q)=sum_i e^{i q.x_i} S_i
    -> exact linear response dE/dc = 2 Cov(a_s, E_L), a_s=(A_s Psi)/Psi
       via spin-flip determinant ratios (rank-2 row updates per quadrature
       node); SR-quadratic predicted gain, cross-fitted. Not an exact E(c).
Cross-fitting: fit even chains, evaluate odd, and swapped.
"""
import numpy as np, itertools, json, sys, time
sys.path.insert(0, '/home/hatch/workspace/qmbl-pencil-iter2')
from state import load_params, DensityFast, orbitals_AB, N, m, L, rs
from fast_eloc import eloc_fast, displacement_fast

SHELLS = [1,2,3,4,5,6,8,9,10,12,14,16,18,19,20,21,22,24,25,26,27]
PRIMARY = [s for s in SHELLS if s <= 18]          # q <= 4.38 ~ cutoff 4.5
COEF = 1e6 / rs**2 * 0.5 / N                     # kinetic prefactor uHa/e
S_LAB = np.array([1.0]*m + [-1.0]*m)              # 2*Sz per row

def shell_q(s):
    return np.array([2*np.pi/L*np.array(n, float)
                     for n in itertools.product(range(-6, 7), repeat=3)
                     if sum(v*v for v in n) == s])

QS = {s: shell_q(s) for s in SHELLS}

def sz_features(X, grad0):
    """F (S,), Acoef (S,), Bmat (S,S) for exact E_L(c) of Sz form."""
    S = len(SHELLS); F = np.zeros(S); Acoef = np.zeros(S)
    gradF = np.zeros((S, N, 3))
    for si, s in enumerate(SHELLS):
        q = QS[s]; nq = len(q)
        ph = np.exp(1j * X @ q.T)                 # (N,nq)
        Mq = (S_LAB/2) @ ph                       # (nq,)
        F[si] = np.sum(np.abs(Mq)**2) / (N*nq)
        # grad_i F = 1/(N nq) sum_q Re[i s_i q Mq* e^{iq.x_i}]
        t = (Mq.conj()[None, :] * ph)             # (N,nq)
        gradF[si] = np.einsum('iq,qd->id', (1j*S_LAB[:, None]*t).real, q) / (N*nq)
        q2 = np.sum(q*q, 1)
        lap = np.sum(q2[None, :]/2 - q2[None, :]*(S_LAB[:, None]*t).real) / (N*nq)
        Acoef[si] = lap + 2*np.sum(grad0*gradF[si])
    Bmat = np.einsum('sid,tid->st', gradF, gradF)
    return F, Acoef, Bmat, gradF

def pencil_det_ratio_setup(Y, theta):
    """Per quadrature node: signed det, H = Borb @ Minv[m:,:]."""
    sigma, eps = np.exp(theta[0]), theta[1]
    Aorb, Borb = orbitals_AB(Y, sigma, eps)
    mask = np.array([1.0]*m + [0.0]*m)
    x, w = np.polynomial.legendre.leggauss(14)
    ts, ws = (x+1)/2, w/2
    dets, Hs = [], []
    for t in ts:
        Mt = np.hstack([Aorb, Borb*(1-mask-t)[:, None]])
        sign, logabs = np.linalg.slogdet(Mt)
        dets.append(sign*np.exp(logabs))
        Minv = np.linalg.inv(Mt)
        Hs.append(Borb @ Minv[m:, :])
    return np.array(dets), ws, np.array(Hs), Aorb, Borb

def flip_ratios(Y, theta):
    """R[i,j] = Psi(mask with i,j flipped)/Psi(mask), i up, j down (orig order)."""
    dets, ws, Hs, Aorb, Borb = pencil_det_ratio_setup(Y, theta)
    denom = np.sum(ws*dets)
    # ratio_t(i,j) = det(I + [[Hii,-Hij],[Hji,-Hjj]]) with H=Hs[t]
    H = Hs                                        # (14,N,N)
    Hii = H[:, :m, :m].diagonal(axis1=1, axis2=2) # (14,m) diag over up
    Hjj = H[:, m:, m:].diagonal(axis1=1, axis2=2) # (14,m)
    Hij = H[:, :m, m:]                            # (14,m,m)
    Hji = H[:, m:, :m]
    det2 = ((1+Hii[:, :, None])*(1-Hjj[:, None, :])
            - (-Hij)*(Hji.transpose(0, 2, 1)))
    R = np.einsum('t,tij->ij', ws*dets, det2) / denom
    return R, dets, ws, Aorb, Borb

def invariant_a(X, F, R):
    """a_s = F_s + 1/2 + sum_{i up,j down} K_s(i,j) R[i,j]."""
    d = X[:m, None, :] - X[m:, None, :]           # (m,m,3), no MIC (phase exact)
    a = np.zeros(len(SHELLS))
    for si, s in enumerate(SHELLS):
        q = QS[s]
        K = np.cos(np.einsum('ijd,qd->ijq', d, q)).mean(axis=2) / N
        a[si] = F[si] + 0.5 + np.sum(K*R)
    return a

def validate(X, theta, b, shape):
    rng = np.random.default_rng(0)
    F, Acoef, Bmat, gradF = sz_features(X, np.zeros((N, 3)))
    # FD grad check, shell index 0 and 5
    for si in (0, 5):
        i, dlt = 3, 1e-6
        Xp = X.copy(); Xp[i, 1] += dlt
        Xm = X.copy(); Xm[i, 1] -= dlt
        fp = sz_features(Xp, np.zeros((N, 3)))[0][si]
        fm = sz_features(Xm, np.zeros((N, 3)))[0][si]
        print(f'FD grad shell {SHELLS[si]}: analytic {gradF[si,i,1]:.8f} fd {(fp-fm)/(2*dlt):.8f}')
    # flip ratio vs direct mask' determinant
    Y, J, lapY = displacement_fast(X, b, shape)
    R, dets, ws, Aorb, Borb = flip_ratios(Y, theta)
    mask = np.array([1.0]*m + [0.0]*m)
    for (i, j) in [(0, m), (5, m+7), (26, 53)]:
        mask2 = mask.copy(); mask2[i] = 0; mask2[j] = 1
        x, w = np.polynomial.legendre.leggauss(14)
        tot = 0.0
        for t, wt in zip((x+1)/2, w/2):
            Mt = np.hstack([Aorb, Borb*(1-mask2-t)[:, None]])
            sg, la = np.linalg.slogdet(Mt); tot += wt*sg*np.exp(la)
        print(f'flip ({i},{j}): rank2 {R[i,j-m]:.10f} direct {tot/np.sum(ws*dets):.10f}')
    return R

def main():
    theta, b, shape, dvec = load_params('iter2')
    dens = DensityFast(dvec)
    validate(np.load('/home/hatch/workspace/qmbl-pencil-iter2/chain_iter2_0.npz')['configs'][0],
             theta, b, shape)
    rows = []
    t0 = time.time()
    for chain in range(20):
        d = np.load(f'/home/hatch/workspace/qmbl-pencil-iter2/chain_iter2_{chain}.npz')
        idx = np.arange(0, len(d['E']), 3)
        for ii in idx:
            X = d['configs'][ii]
            E0, grad0, lp, canc, gcom = eloc_fast(X, theta, b, shape, dens)
            F, Acoef, Bmat, _ = sz_features(X, grad0)
            Y, J, lapY = displacement_fast(X, b, shape)
            R, *_ = flip_ratios(Y, theta)
            a = invariant_a(X, F, R)
            rows.append((chain, E0, F, Acoef, Bmat, a))
        print(chain, f'{time.time()-t0:.0f}s', flush=True)
    np.savez_compressed('/home/hatch/workspace/qmbl-o32-spin-fourier/bank_features.npz',
                        chain=np.array([r[0] for r in rows]),
                        E0=np.array([r[1] for r in rows]),
                        F=np.array([r[2] for r in rows]),
                        Acoef=np.array([r[3] for r in rows]),
                        Bmat=np.array([r[4] for r in rows]),
                        a=np.array([r[5] for r in rows]),
                        shells=np.array(SHELLS))
    print('saved', len(rows))

if __name__ == '__main__':
    main()
