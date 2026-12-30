"""Hand-written forward Laplacian of wf.logpsi, batched. Equal to automatic differentiation (test_lap.py), far faster.

Arrays carry the feature index first: value (D,B,n), Jacobian (D,B,n,T) with T = 3 N electron coordinates, Laplacian
(D,B,n). Pair functions are differentiated analytically in s = r^2, and the parts of a Jacobian that involve one or
two electrons only are added in place instead of being multiplied out.
"""
import jax, jax.numpy as jnp, numpy as np
from wf import _rbf


def rbf2(l, s):
    """f, df/ds, d2f/ds2 of exp(1-sqrt(s/b^2+1))."""
    b2 = jnp.exp(-2*l); q = jnp.sqrt(s[..., None]*b2+1.); f = jnp.exp(1.-q)
    f1 = -f*b2/(2*q)
    f2 = f*b2*b2/(4*q*q)*(1.+1./q)
    return f, f1, f2


def mm(w, x):
    """(Din,Dout) weights on a feature-first array."""
    return jnp.tensordot(w, x, (0, 0))


def lin(q, u):
    v, J, L = u
    return mm(q["w"], v)+q["b"].reshape((-1,)+(1,)*(v.ndim-1)), mm(q["w"], J), mm(q["w"], L)


def tanh(u):
    v, J, L = u
    y = jnp.tanh(v); d = 1-y*y
    return y, d[..., None]*J, d*(L-2*y*jnp.sum(J*J, -1))


def filt(A, F):
    """Pair filters W, W1, W2 with shape (D,B,i,j)."""
    f, f1, f2 = F
    o = jnp.moveaxis(jnp.concatenate([f, f1, f2], 0)@A, -1, 0)
    B = f.shape[0]
    return o[:, :B], o[:, B:2*B], o[:, 2*B:]


def value_grad_lap(p, g, x):
    """x (B,3N) -> log|psi| (B,), gradient (B,3N), Laplacian of log|psi| (B,)."""
    R, c, Lam = g["R"], g["c"], g["L"]
    n = R.shape[0]; nu = n//2; B = x.shape[0]; T = 3*n
    x = x.reshape(B, n, 3)
    dt = x.dtype
    a_v = x[:, :, None]-R[None, None]; s_en = jnp.sum(a_v**2, -1)           # B i a 3
    e_v = x[:, :, None]-x[:, None]; s_ee = jnp.sum(e_v**2, -1)              # B i j 3
    Fen, Fee = rbf2(p["rl"]["en"], s_en), rbf2(p["rl"]["ee"], s_ee)
    up = np.arange(n) < nu
    same = jnp.asarray((up[:, None] == up[None]) & ~np.eye(n, dtype=bool), dt)
    opp = jnp.asarray(up[:, None] != up[None], dt)
    I = jnp.eye(n, dtype=dt)

    def dense(Jd):
        """(D,B,n,3), each electron's own derivative -> (D,B,n,T)."""
        return (Jd[..., None, :]*I[:, :, None]).reshape(Jd.shape[:3]+(T,))

    def own(J):
        """dense -> each electron's derivative with respect to itself."""
        return jnp.einsum("dbiik->dbik", J.reshape(J.shape[:3]+(n, 3)))

    def msg_ee(A, mask, v, J, L, sparse):
        W, W1, W2 = filt(A, Fee)
        W, W1, W2 = W*mask, W1*mask, W2*mask
        m = jnp.sum(W*v[:, :, None], -1)
        G = 2*W1[..., None]*e_v                                             # dW/dx_i ; dW/dx_j = -G
        Gv = G*v[:, :, None, :, None]
        blk = -Gv + dense(jnp.sum(Gv, 3)).reshape(Gv.shape)
        if sparse:
            blk = blk + W[..., None]*J[:, :, None]
            Jm = blk.reshape(blk.shape[:3]+(T,))
            cross = -jnp.sum(G*J[:, :, None], (-1, -2))
        else:
            Jm = W@J + blk.reshape(blk.shape[:3]+(T,))
            Jr = jnp.swapaxes(J.reshape(J.shape[:3]+(n, 3)), 2, 3)          # i j 3 : d v_j / d x_i
            cross = jnp.sum(G*(Jr-own(J)[:, :, None]), (-1, -2))
        Lm = jnp.sum(W*L[:, :, None] + 2*(4*s_ee*W2+6*W1)*v[:, :, None], -1) + 2*cross
        return m, Jm, Lm

    cc = c@p["ec"]["w"]+p["ec"]["b"]                                        # a D
    ccT = cc.T[:, None, None]
    W, W1, W2 = filt(p["en"], Fen)
    v0 = jnp.sum(W*ccT, -1)
    J0 = jnp.sum(2*W1[..., None]*a_v*ccT[..., None], 3)
    L0 = jnp.sum((4*s_en*W2+6*W1)*ccT, -1)
    h, Jh, Lh = tanh(lin(p["e0"], (v0, J0, L0)))
    cT = jnp.broadcast_to(c.T[:, None], (c.shape[1], B, n))
    for il, q in enumerate(p["lay"]):
        sp = il == 0
        Ms = msg_ee(q["A_s"], same, *lin(q["B_s"], (h, Jh, Lh)), sp)
        Mo = msg_ee(q["A_o"], opp, *lin(q["B_o"], (h, Jh, Lh)), sp)
        # electrons to atoms
        W, W1, W2 = filt(q["nat"], Fen)
        G = 2*W1[..., None]*a_v                                             # D B i a 3
        Jo = Jh if sp else own(Jh)
        Wt = jnp.swapaxes(W, 2, 3)
        blk = jnp.swapaxes(G*h[:, :, :, None, None], 2, 3)                  # D B a i 3
        if sp: blk = blk+Wt[..., None]*Jh[:, :, None]
        lapi = W*Lh[..., None]+(4*s_en*W2+6*W1)*h[..., None]+2*jnp.sum(G*Jo[:, :, :, None], -1)
        vi = W*h[..., None]
        sgn = jnp.asarray(np.where(up, 1., -1.), dt)
        N, Df = jnp.sum(vi, 2), jnp.sum(vi*sgn[:, None], 2)
        fl = blk.reshape(blk.shape[:3]+(T,)); sT = jnp.repeat(sgn, 3)
        if sp: JN, JD = fl, fl*sT
        else:
            JN = fl+Wt@Jh; JD = fl*sT+(Wt*sgn)@Jh
        LN, LD = jnp.sum(lapi, 2), jnp.sum(lapi*sgn[:, None], 2)
        sq = Df**2, 2*Df[..., None]*JD, 2*Df*LD+2*jnp.sum(JD*JD, -1)
        D = N.shape[0]; w = q["at"]["w"]
        u = (mm(w, jnp.concatenate([N, sq[0], cT], 0))+q["at"]["b"][:, None, None],
             mm(w[:2*D], jnp.concatenate([JN, sq[1]], 0)), mm(w[:2*D], jnp.concatenate([LN, sq[2]], 0)))
        a, Ja, La = tanh(u)
        # atoms to electrons
        W, W1, W2 = filt(q["Aat"], Fen)
        G = 2*W1[..., None]*a_v
        Ma = jnp.sum(W*a[:, :, None], -1)
        JMa = W@Ja+dense(jnp.sum(G*a[:, :, None, :, None], 3))
        Jr = jnp.swapaxes(Ja.reshape(Ja.shape[:3]+(n, 3)), 2, 3)
        LMa = jnp.sum(W*La[:, :, None]+(4*s_en*W2+6*W1)*a[:, :, None]+2*jnp.sum(G*Jr, -1), -1)
        if sp: Jh = dense(Jh)
        cat = [jnp.concatenate(z, 0) for z in ((h, Ms[0], Mo[0], Ma), (Jh, Ms[1], Mo[1], JMa), (Lh, Ms[2], Mo[2], LMa))]
        d = lin(q["m2"], tanh(lin(q["m1"], cat)))
        h, Jh, Lh = h+d[0], Jh+d[1], Lh+d[2]

    # Jastrow factor
    j = p["jas"]; cu = p["cusp"]
    y, Jy, Ly = tanh(lin(j["l1"], (h, Jh, Lh)))
    l2 = j["l2"]
    lnJ = jnp.tensordot(l2, jnp.sum(y, -1), 1); gJ = jnp.tensordot(l2, jnp.sum(Jy, 2), 1)
    lJ = jnp.tensordot(l2, jnp.sum(Ly, -1), 1)
    W, W1, W2 = filt(j["an"], Fen)
    G = 2*W1[..., None]*a_v; lw = 4*s_en*W2+6*W1
    s4 = sgn[:, None]
    N, Df = jnp.sum(W, 2), jnp.sum(W*s4, 2)                                 # D B a
    LN, LD = jnp.sum(lw, 2), jnp.sum(lw*s4, 2)
    Gt = jnp.swapaxes(G, 2, 3).reshape(G.shape[0], B, n, T)
    JD = Gt*sT
    D = N.shape[0]; w = j["a1"]["w"]
    u = (mm(w, jnp.concatenate([N, Df**2, cT], 0))+j["a1"]["b"][:, None, None],
         mm(w[:2*D], jnp.concatenate([Gt, 2*Df[..., None]*JD], 0)),
         mm(w[:2*D], jnp.concatenate([LN, 2*Df*LD+2*jnp.sum(JD*JD, -1)], 0)))
    y, Jy, Ly = tanh(u); a2 = j["a2"]
    lnJ += jnp.tensordot(a2, jnp.sum(y, -1), 1); gJ += jnp.tensordot(a2, jnp.sum(Jy, 2), 1)
    lJ += jnp.tensordot(a2, jnp.sum(Ly, -1), 1)
    cs, co = j["ee_s"], j["ee_o"]
    P = [(f@cs)*same+(f@co)*opp for f in Fee]
    lnJ += .5*jnp.sum(P[0], (1, 2)); g3 = jnp.sum(2*P[1][..., None]*e_v, 2)
    lJ += jnp.sum(4*s_ee*P[2]+6*P[1], (1, 2))
    a, bs, bo = jnp.exp(cu["en"]), jnp.exp(cu["s"]), jnp.exp(cu["o"])
    r = jnp.sqrt(s_en); e = jnp.exp(-a*r)
    lnJ += jnp.sum(e, (1, 2))/a; g3 -= jnp.sum((e/r)[..., None]*a_v, 2); lJ += jnp.sum(e*(a-2/r), (1, 2))
    r = jnp.sqrt(s_ee+I)
    es, eo = .25*jnp.exp(-bs*r)*same, .5*jnp.exp(-bo*r)*opp
    lnJ -= .5*jnp.sum(es/bs+eo/bo, (1, 2)); g3 += jnp.sum(((es+eo)/r)[..., None]*e_v, 2)
    lJ += jnp.sum(es*(2/r-bs)+eo*(2/r-bo), (1, 2))
    gJ = gJ+g3.reshape(B, T)

    # pairing determinants
    o = p["orb"]; K, M, S = o["z"].shape; Q = K*M*S
    z = jnp.exp(o["z"]).reshape(Q, 1, 1, 1)
    d = jnp.sqrt(s_en+.25); ex = jnp.exp(-z*d)                              # Q B i a
    e1 = -z*ex/d                                                            # grad = e1 * a_v
    le = ex*z*z*s_en/d**2-z*ex*(3/d-s_en/d**3)
    wh = o["w"].reshape(Q, -1).T
    am, Jam, Lam_ = mm(wh, h)+o["a"].reshape(Q, 1, 1), mm(wh, Jh), mm(wh, Lh)
    amc = (o["v"].reshape(Q, -1)@c.T)[:, None, None]
    tot = am[..., None]+amc
    six = lambda u: jnp.sum(u.reshape((K, M, S)+u.shape[1:]), 2)
    chi = six(ex*tot)                                                       # K M B i a
    Lm = Lam[:, :, None]
    Yu = Lm@jnp.swapaxes(chi[:, :, :, nu:], -1, -2)                         # K M B a j : right factor of up rows
    Yd = Lm@jnp.swapaxes(chi[:, :, :, :nu], -1, -2)                         # K M B a i
    G0 = jnp.sum(chi[:, :, :, :nu]@Yu, 1)                                   # K B i j

    def side(sel, Y):
        """d G / d(the electrons' amplitudes) for one spin: rows are the electrons of that spin."""
        Yq = jnp.repeat(Y, S, 1).reshape((Q,)+Y.shape[2:])                  # Q B a j
        E = ex[:, :, sel]@Yq                                                # Q B i j
        t = (e1*tot)[:, :, sel]
        own3 = jnp.stack([(t*a_v[None, :, sel, :, k])@Yq for k in range(3)], -1)      # Q B i j 3
        dex = jnp.stack([(e1[:, :, sel]*a_v[None, :, sel, :, k])@Yq for k in range(3)], -1)
        Jo = own(Jam)[:, :, sel]
        lp = (le*tot)[:, :, sel]@Yq+E*Lam_[:, :, sel][..., None]+2*jnp.sum(dex*Jo[:, :, :, None], -1)
        ks = lambda u: jnp.sum(u.reshape((K, M*S)+u.shape[1:]), 1)
        Ek = E.reshape((K, M*S)+E.shape[1:]); Jk = Jam[:, :, sel].reshape((K, M*S, B, -1, T))
        # dense part: sum_q J_q(i,t) E_q(i,j) -> K B i t j
        De = jnp.swapaxes(jnp.moveaxis(Jk, 1, -1)@jnp.moveaxis(Ek, 1, -2), -1, -2)    # K B i j t
        return De, ks(own3), ks(lp)

    U, D_ = slice(0, nu), slice(nu, n)
    Du, ou, lu = side(U, Yu)
    Dd, od, ld = side(D_, Yd)
    Iu, Id = I[U], I[D_]
    dG = Du+jnp.swapaxes(Dd, 2, 3)                                          # K B i j T
    sh = (K, B, nu, n-nu, n, 3)
    ownu = ou[..., None, :]*Iu[:, None, :, None]
    ownd = jnp.swapaxes(od, 2, 3)[..., None, :]*Id[None, :, :, None]
    dG = dG.reshape(sh)+ownu+ownd
    # second derivatives that mix a row and a column: 2 sum_t d chi_up . L . d chi_dn
    Js = Jam.reshape(K, M, S, B, n, T)
    # d chi_i = sum_s ex_s(i,a) J_s(i,t) + own(i,a,3)
    ck = six((e1*tot)[..., None]*a_v[None])                                 # K M B i a 3
    exu, exd = ex[:, :, U].reshape(K, M, S, B, nu, n), ex[:, :, D_].reshape(K, M, S, B, n-nu, n)
    LE = jnp.einsum("kmac,kmsbjc->kmsbja", Lam, exd)
    mix = 0.
    for s1 in range(S):
        for s2 in range(S):
            X = exu[:, :, s1]@jnp.swapaxes(LE[:, :, s2], -1, -2)            # K M B i j
            JJ = Js[:, :, s1][:, :, :, U]@jnp.swapaxes(Js[:, :, s2][:, :, :, D_], -1, -2)
            mix = mix+jnp.sum(X*JJ, 1)
        LEs = jnp.swapaxes(LE[:, :, s1], -1, -2)                            # K M B a j
        Jd_i = Js[:, :, s1][:, :, :, D_].reshape(K, M, B, n-nu, n, 3)[..., U, :]       # j, i, 3 : d amp_j / d x_i
        Ju_j = Js[:, :, s1][:, :, :, U].reshape(K, M, B, nu, n, 3)[..., D_, :]
        LEu = jnp.swapaxes(jnp.einsum("kmac,kmbic->kmbia", Lam, exu[:, :, s1]), -1, -2)
        for k in range(3):
            mix = mix+jnp.sum((ck[:, :, :, U, :, k]@LEs)*jnp.swapaxes(Jd_i[..., k], -1, -2), 1)
            mix = mix+jnp.sum(jnp.swapaxes(ck[:, :, :, D_, :, k]@LEu, -1, -2)*Ju_j[..., k], 1)
    lG = lu+jnp.swapaxes(ld, 2, 3)+2*mix
    pk = p["lam"]["p"]                                                      # K NR
    q0, q1, q2 = [jnp.moveaxis(f[:, U, D_]@pk.T, -1, 0) for f in Fee]       # K B i j
    q0 = 1.+q0; ev = e_v[None, :, U, D_]
    gq = 2*q1[..., None]*ev
    dif = jnp.einsum("qbijix->qbijx", dG[:, :, :, :, U])-jnp.einsum("qbijjx->qbijx", dG[:, :, :, :, D_])
    lG = lG*q0+G0*2*(4*s_ee[None, :, U, D_]*q2+6*q1)+2*jnp.sum(gq*dif, -1)
    dG = dG*q0[..., None, None]+(G0[..., None]*gq)[..., None, :]*(Iu[:, None, :, None]-Id[None, :, :, None])
    G0 = G0*q0
    inv = jnp.linalg.inv(G0); sg, ldt = jnp.linalg.slogdet(G0)
    V = (inv@dG.reshape(K, B, nu, -1)).reshape(K, B, nu, nu, T)
    gk = jnp.einsum("kbiit->kbt", V)
    lk = jnp.einsum("kbji,kbij->kb", inv, lG)-jnp.sum(V*jnp.swapaxes(V, 2, 3), (2, 3, 4))
    ldt = ldt+p["mix"][:, None]; mx = jnp.max(ldt, 0)
    wk = sg*jnp.exp(ldt-mx); tt = jnp.sum(wk, 0); wk = wk/tt
    gd = jnp.sum(wk[..., None]*gk, 0)
    ld = jnp.sum(wk*(lk+jnp.sum(gk*gk, -1)), 0)-jnp.sum(gd*gd, -1)
    return jnp.log(jnp.abs(tt))+mx+lnJ, gJ+gd, lJ+ld
