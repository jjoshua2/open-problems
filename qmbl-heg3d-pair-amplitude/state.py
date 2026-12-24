# Dense 3D electron gas (sc, bcc or fcc cell, Gamma, closed shells): pair functions, momentum-dependent backflow, correlated pair motion, lifts of pairs.
# Prepared by an AI system (Claude).  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, N * 3) in
# bohr with the N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
#   psi = exp(U) (1 + P) det_up det_dn          lengths in rs, G: reciprocal vectors of the cell, g = G / |G|, r_ij = r_i - r_j
#   U     = contact terms (slopes 1/2 and 1/4 per bohr) + sum_pairs sum_G u(|G|) cos G.r_ij / N
#           + sum_i sum_{f <= f'} [v_ff' V_i^f . V_i^f' + a_ff' A_i^f A_i^f'],  V_i^f = sum_j sum_G g sin G.r_ij / N,  A_i^f the same with cos
#   orbital k of electron i:  exp(i alpha - beta) (cos and sin parts),
#     alpha = k.r_i + sum_j sum_G y (k.g) sin G.r_ij / N,   beta = sum_j sum_G s (k.g)^2 cos G.r_ij / N
#   P     = sum_pairs sum_G t cos G.r_ij (g.d_i)(g.d_j) / N acting on the determinants (derivative with respect to alpha's position)
#           + sum_{(k,l) -> (K,L)} l_c R_up(K <- k) R_dn(L <- l) / N,   R: ratio of the determinants with orbital k replaced by the empty orbital K,
#           K + L = k + l;  one number l_c per class c = (k^2, l^2, K^2, L^2, |K-k|^2, |L-k|^2) of lifts over the Fermi surface
# Like and unlike spins have their own numbers everywhere.  In the random-phase theory of the gas, u, y, s and t are the first terms of the
# exact pair amplitude in powers of the two particle-hole energies: constant, d + d', d^2 + d'^2 and d d'.
import itertools
import math
import numpy as np
import jax
import jax.numpy as jnp

CONTACT = 0.4                                            # range of the contact terms, in rs
TOP = 160                                                # largest |G|^2 of the wave sums, in units of (2 pi)^2 / volume^(2/3); the parameters say how many stars are used


def waves(lattice, qmax):
    """reciprocal vectors in units of 2 pi / a (a: edge of the cube that holds 1, 2 or 4 cells) up to qmax units of (2 pi)^2 / volume^(2/3), and the number of cells"""
    cn = {"sc": 1, "bcc": 2, "fcc": 4}[lattice]; top = qmax * cn**(2 / 3) * (1 + 1e-9); n = int(np.sqrt(top))
    ok = {1: lambda a: True, 2: lambda a: sum(a) % 2 == 0, 4: lambda a: len({b % 2 for b in a}) == 1}[cn]
    return [a for a in itertools.product(range(-n, n + 1), repeat=3) if ok(a) and sum(b * b for b in a) <= top], cn


def half(lattice, qmax):
    """one of each pair +-G, sorted into stars; returns the vectors and the star of each"""
    w = [a for a in waves(lattice, qmax)[0] if a > (0, 0, 0)]
    key = lambda a: (sum(b * b for b in a), sorted(map(abs, a), reverse=True)); w.sort(key=lambda a: (key(a), a)); u = sorted({(key(a)[0], tuple(key(a)[1])) for a in w})
    return np.array(w, float), np.array([u.index((key(a)[0], tuple(key(a)[1]))) for a in w])


def lifts(lattice, n, dmax=6):
    """two unlike electrons lifted from k, l to K, L (K in the positive half, the other half gives the complex conjugate) by D = K^2 + L^2 - k^2 - l^2 <= dmax,
    in units of (2 pi)^2 / volume^(2/3); returns occupied and empty vectors, the lifts (k, l, K, L, class) and the classes, sorted by D"""
    sq = lambda a: sum(b * b for b in a); w, cn = waves(lattice, 60); w.sort(key=lambda a: (sq(a), a)); dmax = dmax * cn**(2 / 3) * (1 + 1e-9)
    occ = w[:n]; emp = {a: i for i, a in enumerate(w[n:]) if sq(a) < dmax + sq(occ[-1])}; out = []
    for (i, k), (j, l), (a, K) in itertools.product(enumerate(occ), enumerate(occ), emp.items()):
        K, a = a, K; Q = tuple(x + y - z for x, y, z in zip(k, l, K))
        if K < (0, 0, 0) or Q not in emp or sq(K) + sq(Q) - sq(k) - sq(l) > dmax: continue
        one, two = sorted([(sq(k), sq(K)), (sq(l), sq(Q))]); c = (one[0], two[0], one[1], two[1], sq(tuple(x - y for x, y in zip(K, k))), sq(tuple(x - y for x, y in zip(Q, k)))); out.append((i, j, a, emp[Q], c))
    cls = sorted({c for *_, c in out}, key=lambda c: (c[2] + c[3] - c[0] - c[1], c)); return np.array(occ, float), np.array(list(emp), float), np.array([(*o, cls.index(c)) for *o, c in out]), cls


def keep(*f):
    """the arrays f, unchanged.  The product with the unit matrix makes the XLA compiler store them; without it, it computes them again for every use (14 times the cosines below)"""
    return tuple(jnp.tensordot(np.eye(len(f)), jnp.stack(f), 1))


def cossin(x):
    """cos and sin by their power series at half the angle; the XLA compiler has no vector version of its own, this is about 10 times faster"""
    h = np.pi * (x / (2 * np.pi) - jnp.round(x / (2 * np.pi))); y = h * h; c, s = 0., 0.
    for k in range(11, -1, -1): c = c * y + (-1)**k / math.factorial(2 * k); s = s * y + (-1)**k / math.factorial(2 * k + 1)
    s = s * h; return 1 - 2 * s * s, 2 * s * c


def nearest(d, a, cn):
    """nearest image of the separations d in the sc, bcc or fcc lattice with cube edge a"""
    d = d - a * jnp.round(d / a)
    if cn == 1: return d
    e = d - jnp.where(d > 0, .5, -.5) * a; c = [d, e] if cn == 2 else [d] + [jnp.where(np.arange(3) == m, d, e) for m in range(3)]; c = jnp.stack(c)
    return jnp.take_along_axis(c, jnp.argmin((c**2).sum(-1), 0)[None, :, None], 0)[0]


def build(instance, rule=True):                                                                 # rule=False: plain automatic differentiation, for tests
    p = instance["params"]
    if instance["model"] != "HEG3D" or instance["lattice"] not in ("sc", "bcc", "fcc") or p.get("twist", "Gamma") != "Gamma": raise ValueError("this state is for sc, bcc and fcc cells at Gamma")
    lat = instance["lattice"]; cn = {"sc": 1, "bcc": 2, "fcc": 4}[lat]
    n = (int(p["N_up"]), int(p["N_dn"])); N = sum(n); rs = float(p["rs"]); L = (4 * np.pi * N * cn / 3)**(1 / 3); b = 2 * np.pi / L; radius = L * {1: .5, 2: 3**.5 / 4, 4: 2**.5 / 4}[cn]
    sym = np.array([[0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]]); at6 = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]]); spin = (np.arange(N) >= n[0]) * 1
    i, j = np.triu_indices(N, 1); pairs = [(i[m], j[m]) for m in (spin[i] == spin[j], spin[i] != spin[j])]             # like pairs (first up-up, then down-down), unlike pairs
    contact = lambda R, ty: -rs * (.25, .5)[ty] * CONTACT * jnp.exp(-R / CONTACT) * jnp.where(R < radius, 1 - (R / radius)**2, 0.)**3
    occ = []
    for m in n:
        if m == 0: occ.append(np.zeros((0, 3))); continue
        w, _ = half(lat, 20); k2 = (w**2).sum(1); o = np.argsort(k2, kind="stable")[:(m - 1) // 2]
        if m % 2 == 0 or (m > 1 and (k2 <= k2[o[-1]]).sum() != len(o)): raise ValueError("not a closed shell")
        occ.append(b * w[o])
    if n[0] == n[1]:
        full, emp, lift, _ = lifts(lat, n[0]); h = len(occ[0]); wave = np.zeros((2, n[0], n[0]))                              # orbitals 1, cos, sin -> plane waves
        for a, k in enumerate(full):
            if not k.any(): wave[0, a, 0] = 1; continue
            m, sg = next((m, sg) for m in range(h) for sg in (1, -1) if np.allclose(occ[0][m], sg * b * k)); wave[0, a, 1 + m] = .5; wave[1, a, 1 + h + m] = -.5 * sg

    # The sums over other electrons: U, X (backflow), Z (second order) and the pair tensors of the correlated motion, tau_ab(r_ij) = 2 / N sum_G t g_a g_b cos G.r_ij.
    # w: numbers u, y, s, t of every G for like and unlike spins; v, a: three-electron terms; r: positions in rs.
    turn = cossin if rule else lambda f: (jnp.cos(f), jnp.sin(f))

    @jax.custom_jvp
    def field(w, v, a, r):
        G, st = grid(w["u"].shape[1]); g = G / np.sqrt((G**2).sum(1))[:, None]; m2, m4, m3 = w["s"].shape[1], w["t"].shape[1], v.shape[0] // 2; low = int((st < m3).sum()); one = (np.arange(m3)[:, None] == st[:low]) * 1.
        c, s = keep(*turn(r @ G.T)); tot = lambda f: jnp.stack([f[:n[0]].sum(0), f[n[0]:].sum(0)]); tc, ts = tot(c), tot(s); gg = g[:, sym[0]] * g[:, sym[1]]
        size = np.array(n)[:, None]; mine = [slice(0, n[0]), slice(n[0], N)]
        U = (w["u"][0] @ (tc**2 + ts**2 - size).sum(0)) / N + 2 / N * w["u"][1] @ (tc[0] * tc[1] + ts[0] * ts[1])
        # an electron meets the sums over its own spin (0) and the other one (1); its own share is 1 in a sum of cosines and 0 in one of sines
        own = lambda f, z, m: [2 / N * (z[0] * f[t, :m] + z[1] * f[1 - t, :m])[:, None] for t in (0, 1)]
        X = r + jnp.concatenate([s[I] @ (p * g) - c[I] @ (q * g) for I, p, q in zip(mine, own(tc, w["y"], None), own(ts, w["y"], None))])
        Z = jnp.concatenate([c[I, :m2] @ (p * gg[:m2]) + s[I, :m2] @ (q * gg[:m2]) for I, p, q in zip(mine, own(tc, w["s"], m2), own(ts, w["s"], m2))]) - 2 / N * w["s"][0] @ gg[:m2]
        if m3:                                                                                                            # three-electron terms
            cl, sl = c[:, :low], s[:, :low]; C, S = (tc[spin, :low] - cl, tc[1 - spin, :low]), (ts[spin, :low] - sl, ts[1 - spin, :low])     # sums over the like and the unlike others
            A = jnp.concatenate([2 / N * (cl * f + sl * o) @ one.T for f, o in zip(C, S)], 1); V = jnp.concatenate([jnp.einsum("ig,fga->ifa", 2 / N * (sl * f - cl * o), one[:, :, None] * g[:low]) for f, o in zip(C, S)], 1)
            U = U + jnp.einsum("ifa,fh,iha->", V, v, V) + jnp.einsum("if,fh,ih->", A, a, A)
        U = U + sum(contact(jnp.sqrt((nearest(r[i] - r[j], L, cn)**2).sum(1)), ty).sum() for ty, (i, j) in enumerate(pairs))
        tau = tuple(((c[i, :m4] * c[j, :m4] + s[i, :m4] * s[j, :m4]) * (2 / N * t)) @ gg[:m4] for (i, j), t in zip(pairs, w["t"]))
        return U, X, Z, tau

    # Its derivatives.  Every sum depends on r only through the separations r_ij, so three derivatives per pair replace the 3 N of automatic differentiation.
    # The rule gives the exact gradient and the exact sum of the second derivatives (Laplacian), which is all that a kinetic energy uses; single second
    # derivatives and derivatives with respect to the parameters are not followed.  check.py compares it with plain automatic differentiation.
    @field.defjvp
    def slopes(primals, tangents):
        r, dr = primals[3], tangents[3]; w, v, a, r0 = jax.lax.stop_gradient(primals); second = ((r - r0) * dr).sum() / (3 * N)
        G, st = grid(w["u"].shape[1]); q2 = (G**2).sum(1); g = G / np.sqrt(q2)[:, None]; m2, m4, m3 = w["s"].shape[1], w["t"].shape[1], v.shape[0] // 2; low = int((st < m3).sum()); one = (np.arange(m3)[:, None] == st[:low]) * 1.
        c, s = keep(*cossin(r0 @ G.T)); g2 = g[:, sym[0]] * g[:, sym[1]]; gG = (g[:, :, None] * G[:, None]).reshape(-1, 9); g2G = (g2[:, :, None] * G[:, None]).reshape(-1, 18)
        dU, lU, DX, DZ, DA, DV, lX, lZ, lA, lV, dT = jnp.zeros((N, 3)), 0., [], [], [], [], 0., 0., [], [], []

        def add(f, F, odd):                                                                                               # dense derivative of sum_j f(r_ij) from the slopes F of the pairs
            i, j = pairs[f]; D = jnp.zeros((N, N) + F.shape[1:]).at[i, j].set(-F).at[j, i].set(-F if odd else F); return D.at[np.arange(N), np.arange(N)].set(-D.sum(1))

        def gather(f, F, odd): i, j = pairs[f]; return jnp.zeros((N,) + F.shape[1:]).at[i].add(F).at[j].add(-F if odd else F)
        for ty, (i, j) in enumerate(pairs):
            cp, sp = keep(2 / N * (c[i] * c[j] + s[i] * s[j]), 2 / N * (s[i] * c[j] - c[i] * s[j])); u, y, z, t = (w[k][ty] for k in "uyst")
            d = nearest(r0[i] - r0[j], L, cn); R = jnp.sqrt((d**2).sum(1)); h1 = jax.vmap(jax.grad(lambda R: contact(R, ty))); h2 = jax.vmap(jax.grad(jax.grad(lambda R: contact(R, ty))))
            dU = dU + gather(ty, (h1(R) / R)[:, None] * d - (sp * u) @ G, True); lU = lU + 2 * (h2(R) + 2 * h1(R) / R).sum() - 2 * (cp @ (u * q2)).sum()
            DX.append(add(ty, ((cp * y) @ gG).reshape(-1, 3, 3), True)); lX = lX - 2 * gather(ty, (sp * (y * q2)) @ g, True)
            DZ.append(add(ty, -((sp[:, :m2] * z) @ g2G[:m2]).reshape(-1, 6, 3), False)); lZ = lZ - 2 * gather(ty, (cp[:, :m2] * (z * q2[:m2])) @ g2[:m2], False)
            dT.append((-((sp[:, :m4] * t) @ g2G[:m4]).reshape(-1, 6, 3), -2 * (cp[:, :m4] * (t * q2[:m4])) @ g2[:m4]))
            DV.append(add(ty, (cp[:, :low] @ (one[:, :, None] * gG[:low]).transpose(1, 0, 2).reshape(low, -1)).reshape(-1, m3, 3, 3), True)); DA.append(add(ty, -(sp[:, :low] @ (one[:, :, None] * G[:low]).transpose(1, 0, 2).reshape(low, -1)).reshape(-1, m3, 3), False))
            f2 = np.array([q2[:low][st[:low] == f][0] for f in range(m3)]) if m3 else np.zeros(0); fA, fV = cp[:, :low] @ one.T, (sp[:, :low] @ (one[:, :, None] * g[:low]).transpose(1, 0, 2).reshape(low, -1)).reshape(-1, m3, 3)
            lA.append((gather(ty, fA, False), f2)); lV.append((gather(ty, fV, True), f2))
        if m3:                                                                                                            # three-electron terms
            A, V = jnp.concatenate([f for f, _ in lA], 1), jnp.concatenate([f for f, _ in lV], 1); k2 = np.concatenate([f for _, f in lA]); DA, DV = jnp.concatenate(DA, 2), jnp.concatenate(DV, 2); v, a = v + v.T, a + a.T
            dU = dU + jnp.einsum("ifa,ikfab->kb", jnp.einsum("fh,iha->ifa", v, V), DV) + jnp.einsum("if,ikfb->kb", A @ a, DA)
            lU = lU + jnp.einsum("ikfab,ikfab->", DV, jnp.einsum("fh,ikhab->ikfab", v, DV)) + jnp.einsum("ikfb,ikfb->", DA, jnp.einsum("fh,ikhb->ikfb", a, DA)) - 2 * jnp.einsum("ifa,fh,iha,h->", V, v, V, k2) - 2 * jnp.einsum("if,fh,ih,h->", A, a, A, k2)
        DX, DZ = (sum(f).transpose(0, 2, 1, 3).reshape(-1, 3 * N) for f in (DX, DZ)); flat = dr.reshape(-1)
        return field(*primals), ((dU * dr).sum() + second * lU, dr + (DX @ flat).reshape(N, 3) + second * lX, (DZ @ flat).reshape(N, 6) + second * lZ,
                                                                tuple(jnp.einsum("pcb,pb->pc", D, dr[i] - dr[j]) + second * l for (D, l), (i, j) in zip(dT, pairs)))

    def grid(m):                                                                                                          # the first m waves and their stars
        G, st = half(lat, TOP); return b * G[:m], st[:m]

    def single(q, w, x):
        r = x.reshape(N, 3) / rs; w, v, a = jax.tree.map(lambda f: f + 0 * r[0, 0], (w, q["v"], q["a"]))                    # the verifier's forward Laplacian wants every argument to depend on x
        U, X, Z, tau = (field if rule else field.fun)(w, v, a, r); sign, ln, D, rat = 1., U, [], []
        if "l" in q: k1, k2, K, Q, cls = lift[lift[:, 4] < q["l"].shape[0]].T; used, K = np.unique(np.concatenate([K, Q]), return_inverse=True); K, Q = K.reshape(2, -1)
        for t in (0, 1):
            if n[t] == 0: continue
            I = slice(0, n[0]) if t == 0 else slice(n[0], N); k = occ[t]; h = len(k); kk = np.concatenate([k, b * emp[used]]) if "l" in q else k
            al = X[I] @ kk.T; be = Z[I] @ (kk[:, sym[0]] * kk[:, sym[1]] * np.where(sym[0] == sym[1], 1., 2.)).T
            e = jnp.exp(-be); a, o = keep(e * jnp.cos(al), e * jnp.sin(al)); a, ae, o, oe = a[:, :h], a[:, h:], o[:, :h], o[:, h:]; M = jnp.concatenate([jnp.ones((n[t], 1)), a, o], 1)
            # det M may vanish while psi does not.  Everything is written with M' = M + z e_i e_k^T, z = +-1, at the largest element of the inverse:
            # M' is well conditioned, det M = v det M', and inverse(M) = B + (column a)(row o) / v.  No formula below divides by v.
            B = jnp.linalg.inv(jax.lax.stop_gradient(M)); at = jnp.argmax(jnp.abs(B)); hit = (jnp.arange(B.size) == at).reshape(B.shape) * 1.; z = jnp.where((B * hit).sum() < 0, -1., 1.)
            M = M + z * hit.T; sg, ld = jnp.linalg.slogdet(M); sign, ln = sign * sg, ln + ld; B = jnp.linalg.inv(M)
            col = z * B @ hit.sum(0); row = hit.sum(1) @ B; v = 1 - hit.sum(1) @ col; dM = jnp.stack([jnp.concatenate([jnp.zeros((n[t], 1)), -o * k[:, m], a * k[:, m]], 1) for m in range(3)])
            D.append((dM @ B, (dM @ col).T, row, v))                                                                      # d_a of row i times the inverse
            if "l" in q:                                                                                                  # v R(K <- k), real and imaginary part
                Br, Bi, cr, ci = wave[0] @ B, wave[1] @ B, wave[0] @ col, wave[1] @ col
                rat.append((v * (Br @ ae - Bi @ oe) + jnp.outer(cr, row @ ae) - jnp.outer(ci, row @ oe), v * (Br @ oe + Bi @ ae) + jnp.outer(cr, row @ oe) + jnp.outer(ci, row @ ae)))
        P, one, first = 1., [], 0                                                                                         # correlated motion: d_a^i d_b^j acts on the determinants
        for Da, na, row, v in D:
            m = len(row); i, j = np.triu_indices(m, 1); dg = jnp.einsum("aii->ia", Da); T = tau[0][first:first + len(i)][:, at6]; first += len(i); one.append(v * dg + na * row[:, None])
            two = lambda F, H: ((T @ F[:, :, None])[:, :, 0] * H).sum()                               # sum T_ab H_a F_b
            Dij, Dji = Da[:, i, j].T, Da[:, j, i].T; ri, rj = row[i][:, None], row[j][:, None]
            P = P * v; one[-1] = (one[-1], v, two(v * dg[j] + na[j] * rj, dg[i]) + two(dg[j], na[i] * ri) - two(v * Dji + na[j] * ri, Dij) - two(Dji, na[i] * rj))
        if len(D) == 1: P = P + one[0][2]
        else:
            (e0, v0, l0), (e1, v1, l1) = one; T = tau[1].reshape(n[0], n[1], 6)[:, :, at6]; P = P + l0 * v1 + l1 * v0 + (jnp.einsum("ijab,ia->jb", T, e0) * e1).sum()
        if "l" in q: P = P + 2 / N * (q["l"][cls] * (rat[0][0][k1, K] * rat[1][0][k2, Q] - rat[0][1][k1, K] * rat[1][1][k2, Q])).sum()
        return sign * jnp.sign(P), ln + jnp.log(jnp.abs(P))

    def apply_fn(params, x):
        q = {k: jnp.asarray(v) for k, v in params.items()}; _, st = half(lat, TOP); m = int((st < max(q["u"].shape[1], q["y"].shape[1])).sum()); st = st[:m]                    # numbers of every wave from those of the stars
        w = {k: jnp.concatenate([q[k], jnp.zeros((2, max(0, st[-1] + 1 - q[k].shape[1])))], 1)[:, st if k in "uy" else st[st < q[k].shape[1]]] for k in "uyst"}
        return jax.vmap(lambda y: single(q, w, y))(x)

    return apply_fn
