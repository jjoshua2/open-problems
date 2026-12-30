"""python scope.py TRAINED.npz SAMPLES [family ...]: what would further terms gain? Each family is a set of extra terms in U or in the moves of a round, with coefficient zero.
Gain F.D^-1.F / n with F = -cov(d log psi / d coefficient, E_L) and D from one short move, the state's own numbers projected out.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys
import time

import jax
import jax.numpy as jnp

from train import *
from state import *


def families(c, first, G, G0=None, lattice=None):
    """name -> function of the coordinates of a round: scalars (terms of U) and vectors (n x dim x terms of the move)"""
    n, D = c.n, c.dim
    off = jnp.asarray(~np.eye(n, dtype=bool))
    iu = np.triu_indices(G)

    def base(z, lo=first, count=G):
        d, r2 = c.nearest(z[:, None] - z[None])
        r = jnp.sqrt(jnp.where(off, r2, 1.0))
        g = jnp.where(off & (r < c.rc), 1.0, 0.0)[..., None] * radial(r, c.rc, count, lo)
        h, v = g.sum(1), jnp.einsum('ijl,ija->ila', g, d)
        return d, r, g, h - h.mean(0), v

    def pair(z):
        g = base(z, 0, int(np.ceil(c.rc / STEP)) + 1)[2]
        return g.sum((0, 1)) / 2, None

    def finepair(z):
        d, r2 = c.nearest(z[:, None] - z[None])
        r = jnp.sqrt(jnp.where(off, r2, 1.0))
        t = r[..., None] / (STEP / 2) - jnp.arange(1, int(2 * c.rc / STEP) - 1)
        return (jnp.where(off & (r < c.rc), 1.0, 0.0)[..., None] * bump(t) * jnp.clip(1 - (r[..., None] / c.rc) ** 2, 0, None) ** 3).sum((0, 1)) / 2, None

    def products(z):
        d, r, g, h, v = base(z)
        Q = jnp.einsum('ijl,ija,ijb->ilab', g, d, d)
        return jnp.concatenate([(h.T @ h)[iu], jnp.einsum('ila,ima->lm', v, v)[iu], jnp.einsum('ilab,imab->lm', Q, Q)[iu]]), None

    def octupole(z):
        d, r, g, h, v = base(z)
        T = jnp.einsum('ijl,ija,ijb,ijc->ilabc', g, d, d, d) / 4
        return jnp.einsum('ilabc,imabc->lm', T, T)[iu], None

    def fourth(z):
        d, r, g, h, v = base(z)
        u2 = jnp.einsum('ija,ika->ijk', d, d)  # (d_ij . d_ik)^4
        return jnp.einsum('ijl,ikm,ijk->lm', g, g, u2**4)[iu] / 16, None

    def long(z):
        lo, count = 1, int(c.rc / STEP)
        d, r, g, h, v = base(z, lo, count)
        i = np.triu_indices(count)
        return jnp.concatenate([(h.T @ h)[i], jnp.einsum('ila,ima->lm', v, v)[i]]), None

    def cubic(z):
        d, r, g, h, v = base(z)
        Q = jnp.einsum('ijl,ija,ijb->ilab', g, d, d)
        a = jnp.einsum('il,im,ik->lmk', h, h, h).ravel()[:: G]
        return jnp.concatenate([a, jnp.einsum('ila,ima,ik->lmk', v, v, h)[iu].ravel(), jnp.einsum('ila,ikab,imb->lmk', v, Q, v)[iu].ravel()]), None

    def chain(z):  # partners know their own neighbours
        d, r, g, h, v = base(z)
        w = jnp.einsum('ila,ija->ijl', v, d)
        return jnp.concatenate([jnp.einsum('il,jm,ijk->lmk', h, h, g)[iu].ravel(), jnp.einsum('ila,jma,ijk->lmk', v, v, g)[iu].ravel(), jnp.einsum('ijl,jim,ijk->lmk', w, w, g)[iu].ravel(), jnp.einsum('il,jim,ijk->lmk', h, w, g).ravel()]), None

    def ownmoves(z):  # more functions in the first order of the move
        d, r, g, h, v = base(z, 0, int(np.ceil(c.rc / STEP)))
        return None, jnp.swapaxes(v, 1, 2)

    def gates(z):  # moves along v with factors that the state doesn't have: v^2, h h
        d, r, g, h, v = base(z)
        v2 = jnp.einsum('ila,ima->ilm', v, v)[:, iu[0], iu[1]]
        hh = h[:, iu[0]] * h[:, iu[1]]
        return None, jnp.concatenate([jnp.einsum('ila,ik->ialk', v, v2).reshape(n, D, -1), jnp.einsum('ila,ik->ialk', v, hh).reshape(n, D, -1)], -1)

    def partners(z):  # moves that depend on the neighbours of the partner
        d, r, g, h, v = base(z)
        w = jnp.einsum('ija,jla->ijl', d, v)
        return None, jnp.concatenate([jnp.einsum('ijk,jl,ija->iakl', g, h, d).reshape(n, D, -1), jnp.einsum('ijk,jla->iakl', g, v).reshape(n, D, -1), jnp.einsum('ijk,ijl,ija->iakl', g, w, d).reshape(n, D, -1)], -1)

    def partnersum(z):  # the partner's scalar sums
        d, r, g, h, v = base(z)
        return None, jnp.einsum('ijk,jl,ija->iakl', g, h, d).reshape(n, D, -1)

    def partnervec(z):  # the partner's vector sums
        d, r, g, h, v = base(z)
        return None, jnp.einsum('ijk,jla->iakl', g, v).reshape(n, D, -1)

    def partnerlong(z):
        d, r, g, h, v = base(z)
        return None, jnp.einsum('ijk,ijl,ija->iakl', g, jnp.einsum('ija,jla->ijl', d, v), d).reshape(n, D, -1)

    def round4(z):  # one more round: pair functions, products and first moves of the final coordinates
        a, b = pair(z)[0], products(z)[0]
        return jnp.concatenate([a, b]), None

    def tensormoves(z):
        d, r, g, h, v = base(z)
        Q = jnp.einsum('ijl,ija,ijb->ilab', g, d, d)
        T = jnp.einsum('ijl,ija,ijb,ijc->ilabc', g, d, d, d)
        return None, jnp.concatenate([jnp.einsum('ilab,imb->ialm', Q, v).reshape(n, D, -1), jnp.einsum('ilabc,imbc->ialm', T, Q).reshape(n, D, -1) / 4], -1)

    def density(z, lo=4, count=20):  # density waves of further shells
        out = []
        for k2 in c.shells[lo : lo + count]:
            a = z @ c.k[c.k2 == k2].T
            out.append((jnp.cos(a).sum(0) ** 2 + jnp.sin(a).sum(0) ** 2).sum() / n)
        return jnp.stack(out), None

    def densitymoves(z, lo=4, count=20):
        out = []
        for k2 in c.shells[lo : lo + count]:
            k = c.k[c.k2 == k2]
            a = z @ k.T
            out.append((jnp.sin(a) * jnp.cos(a).sum(0) - jnp.cos(a) * jnp.sin(a).sum(0)) @ k / n)
        return None, jnp.stack(out, -1)

    def ordered(z, power=(1, 2, 3)):  # the order of the crystal: its shortest reciprocal vectors
        a = z @ G0.T
        Q = ((jnp.cos(a).sum(0) ** 2 + jnp.sin(a).sum(0) ** 2) / n**2).mean()
        return n * jnp.stack([Q**k for k in power]), None

    def orderedmoves(z):
        a = z @ G0.T
        C, S = jnp.cos(a).sum(0) / n, jnp.sin(a).sum(0) / n
        v = (jnp.sin(a) * C - jnp.cos(a) * S) @ G0
        w = ((jnp.sin(a) * C - jnp.cos(a) * S) / jnp.sqrt(C**2 + S**2 + 1e-4)) @ G0
        return None, jnp.stack([v, w], -1)

    def invariants(z):  # Landau's invariants of the density waves of the crystal: squares, triangles of waves, fourth order, further stars
        R = lambda G: (jnp.cos(z @ G.T).sum(0) / n, jnp.sin(z @ G.T).sum(0) / n)
        (C, S), size = R(G0), np.round((G0**2).sum(1), 6)
        full = np.concatenate([G0, -G0])
        C2, S2 = jnp.concatenate([C, C]), jnp.concatenate([S, -S])
        tri = [(i, j, k) for i in range(len(full)) for j in range(i) for k in range(j) if abs(full[i] + full[j] + full[k]).max() < 1e-6]
        i, j, k = np.array(tri).T
        T = ((C2[i] + 1j * S2[i]) * (C2[j] + 1j * S2[j]) * (C2[k] + 1j * S2[k])).real.mean()
        a = C**2 + S**2
        Q = a.mean()
        m = np.stack(np.meshgrid(*[np.arange(-3, 4)] * D, indexing='ij'), -1).reshape(-1, D)
        gg = m @ (2 * np.pi * np.linalg.inv(lattice).T)
        k2 = np.round((gg**2).sum(1), 6)
        far = []
        for v in np.unique(k2)[1:]:
            if v > 1.35 * k2[k2 > 0].min() and len(far) < 2:
                Cg, Sg = R(gg[k2 == v])
                far.append((Cg**2 + Sg**2).mean())
        return n * jnp.stack([Q, Q**2, Q**3, T, T * Q, T * T, (a**2).mean(), (a**3).mean(), *far]), None

    def second(z):
        return invariants(z)[0][jnp.array([0, 1, 2, 8, 9])], None

    def third(z):
        return invariants(z)[0][:6], None

    def frame(z):  # coordinates from the lattice point that the density waves show
        a = z @ (2 * np.pi * np.linalg.inv(lattice))
        return z - jnp.arctan2(jnp.sin(a).sum(0), jnp.cos(a).sum(0)) / (2 * np.pi) @ lattice

    def stars(count):
        m = np.stack(np.meshgrid(*[np.arange(-3, 4)] * D, indexing='ij'), -1).reshape(-1, D)
        gg = m @ (2 * np.pi * np.linalg.inv(lattice).T)
        k2 = np.round((gg**2).sum(1), 6)
        return [gg[k2 == v] for v in np.unique(k2)[1 : 1 + count]]

    def landaumoves(z):  # moves of all electrons with the gradient of a function of the order
        a = z @ G0.T
        C, S = jnp.cos(a).sum(0) / n, jnp.sin(a).sum(0) / n
        Q = (C**2 + S**2).mean()
        return None, ((jnp.sin(a) * C - jnp.cos(a) * S) @ G0)[..., None] * jnp.stack([1.0, Q, Q**2])

    def wavemoves(z, terms=(0, 1, 2)):  # the same with the strength of each wave for itself: powers of |rho_k|^2, one over |rho_k|
        a = z @ G0.T
        C, S = jnp.cos(a).sum(0) / n, jnp.sin(a).sum(0) / n
        q = C**2 + S**2
        w = [jnp.ones_like(q), q, q**2, 1 / jnp.sqrt(q + 1e-4), jnp.ones_like(q) * q.mean(), jnp.ones_like(q) * q.mean() ** 2]
        return None, jnp.stack([(jnp.sin(a) * C - jnp.cos(a) * S) @ (G0 * w[t][:, None]) for t in terms], -1)

    def waveorder(z):
        a = z @ G0.T
        q = (jnp.cos(a).sum(0) ** 2 + jnp.sin(a).sum(0) ** 2) / n**2
        return n * jnp.stack([q.mean(), (q**2).mean(), (q**3).mean(), jnp.sqrt(q + 1e-4).mean()]), None

    wavemoves1 = lambda z: wavemoves(z, (0, 1, 2, 3))
    wavemoves2 = lambda z: wavemoves(z, (0, 1, 2, 3, 4, 5))

    def seen(z, wide=1.0):  # the order around each electron: neighbours in a window, weighted with the waves of the lattice
        d, r2 = c.nearest(z[:, None] - z[None])
        w = jnp.where(off, jnp.clip(1 - jnp.where(off, r2, 1.0) / (wide * c.rc) ** 2, 0, None) ** 3, 0.0)
        return (w * jnp.cos(d @ G0.T).mean(-1)).sum(1)

    def local(z):
        q = seen(z) / 5
        return jnp.stack([q.sum(), (q**2).sum(), (q**3).sum()]), None

    def localmoves(z):  # along the gradients of the same sums
        return None, jnp.stack([jax.grad(lambda z: ((seen(z) / 5) ** k).sum())(z) for k in (1, 2, 3)], -1)

    def local2(z):  # and what else it sees: two windows, the radial sums
        h = base(z)[3]
        q, t = seen(z) / 5, seen(z, 0.7) / 3
        return jnp.stack([q.sum(), (q**2).sum(), (q**3).sum(), t.sum(), (t**2).sum(), (t**3).sum(), (q * t).sum(), *(q @ h), *(t @ h)]), None

    def fieldmoves(z):  # towards the lattice points: gradients of its periodic waves, four stars
        y = frame(z)
        return None, jnp.stack([jnp.sin(y @ k.T) @ k / len(k) for k in stars(4)], -1)

    def gatedmoves(z):
        y, h, k = frame(z), base(z)[3], stars(1)[0]
        return None, (jnp.sin(y @ k.T) @ k / len(k))[..., None] * h[:, None]

    def order(z):
        a = z @ G0.T
        return ((jnp.cos(a).sum(0) ** 2 + jnp.sin(a).sum(0) ** 2) / n**2).mean()

    pairglobal = lambda z: (pair(z)[0] * order(z), None)
    productsglobal = lambda z: (products(z)[0] * order(z), None)
    movesglobal = lambda z: (None, jnp.swapaxes(base(z)[4], 1, 2) * order(z))

    def harmonics(d, r):  # of the directions of the lattice: cubic ones of fourth and sixth order, or the sixfold one
        if D == 3:
            e2 = (d / r[..., None]) ** 2
            k4 = (e2**2).sum(-1) - 3 / 5
            return k4, e2.prod(-1) + k4 / 22 - 1 / 105
        t = (jnp.arctan2(d[..., 1], d[..., 0]) - np.arctan2(*lattice[0][::-1])) * 6
        return jnp.cos(t), jnp.cos(2 * t)

    def cubic1(z):  # pair functions that know the directions of the lattice
        d, r, g, h, v = base(z)
        return jnp.concatenate([(g * k[..., None]).sum((0, 1)) for k in harmonics(d, r)]), None

    def cubicsums(z):  # and products of their sums
        d, r, g, h, v = base(z)
        k = (g * harmonics(d, r)[0][..., None]).sum(1)
        return jnp.concatenate([(k.T @ k)[iu], (k.T @ h).ravel()]), None

    def cubicmoves(z):  # moves along d and along the gradient of the harmonic
        d, r, g, h, v = base(z)
        k = harmonics(d, r)[0]
        out = [jnp.einsum('ijl,ij,ija->ial', g, k, d)]
        if D == 3:
            out.append(jnp.einsum('ijl,ija->ial', g, d**3 / r[..., None] ** 2))
        return None, jnp.concatenate(out, -1)

    def latticesums(z):  # the order that an electron sees around it: neighbours weighted with the waves of the lattice
        d, r, g, h, v = base(z)
        q = (g * jnp.cos(d @ G0.T).mean(-1)[..., None]).sum(1)
        return jnp.concatenate([q.sum(0), (q.T @ q)[iu], (q.T @ h).ravel()]), None

    def latticemoves(z):
        d, r, g, h, v = base(z)
        a = d @ G0.T
        q = (g * jnp.cos(a).mean(-1)[..., None]).sum(1)
        q = q - q.mean(0)
        s = jnp.einsum('ijl,ija->ila', g, jnp.sin(a) @ G0 / len(G0))
        by = lambda a, b: jnp.einsum('il,ima->ialm', a, b).reshape(n, D, -1)
        return None, jnp.concatenate([jnp.swapaxes(s, 1, 2), by(q, s), by(h, s), by(q, v)], -1)

    allk = [c.k[c.k2 == k2] for k2 in c.shells]
    peak = 2 * np.pi / np.sqrt(np.pi) * np.sqrt(2 / np.sqrt(3))  # shortest reciprocal vector of the triangular lattice, density 1/pi
    near = [k for k2, k in zip(c.shells, allk) if 0.75 * peak < k2**0.5 < 1.3 * peak]

    def quartic(z):  # fourth and sixth power of single waves near the peak, shell by shell
        out = []
        for k in near:
            a = z @ k.T
            q = (jnp.cos(a).sum(0) ** 2 + jnp.sin(a).sum(0) ** 2) / n
            out += [(q**2).sum(), (q**3).sum() / n**0.5]
        return jnp.stack(out) / 10, None

    flat = np.concatenate([np.concatenate([k, -k]) for k in near])
    ids = {tuple(np.round(v, 5) + 0.0): i for i, v in enumerate(flat)}
    size = np.round((flat**2).sum(1), 5)
    tri = [(i, j, ids[tuple(np.round(-flat[i] - flat[j], 5) + 0.0)]) for i in range(len(flat)) for j in range(i) if tuple(np.round(-flat[i] - flat[j], 5) + 0.0) in ids]
    tri = np.array([t for t in tri if t[2] < t[1]])
    kinds, which = np.unique(np.round(np.sort(size[tri], 1), 4), axis=0, return_inverse=True) if len(tri) else (np.zeros((0, 3)), np.zeros(0, int))

    def triple(z):  # three waves near the peak that add up to zero
        a = z @ flat.T
        R = (jnp.cos(a).sum(0) + 1j * jnp.sin(a).sum(0)) / n**0.5
        t = (R[tri[:, 0]] * R[tri[:, 1]] * R[tri[:, 2]]).real
        return jax.ops.segment_sum(t, jnp.asarray(which.ravel()), len(kinds)) / 10, None

    def hexatic(z, wide=(1.0, 0.6)):  # sixfold order of the bonds: near and over the whole cell
        d, r2 = c.nearest(z[:, None] - z[None])
        r2 = jnp.where(off, r2, 1.0)
        th = (d[..., 0] + 1j * d[..., 1]) ** 6 / r2**3
        out = []
        for cut in (2.6, 3.2):
            w = jnp.where(off, jnp.clip(1 - r2 / cut**2, 0, None) ** 2, 0.0)
            p6 = (w * th).sum(1)
            q = p6.sum() / n
            out += [n * (abs(q) ** 2), n * abs(q) ** 4, (abs(p6) ** 2).sum(), (abs(p6) ** 4).sum() / 10]
            for lo, hi in ((2.0, 4.5), (4.0, 7.0), (6.5, 9.5)):
                g = jnp.where(off, jnp.clip(1 - ((jnp.sqrt(r2) - (lo + hi) / 2) / ((hi - lo) / 2)) ** 2, 0, None) ** 2, 0.0)
                out.append((g * (p6[:, None] * jnp.conj(p6[None])).real).sum())
        return jnp.stack(out), None

    return dict(quartic=quartic, triple=triple, hexatic=hexatic, local=local, localmoves=localmoves, local2=local2, landaumoves=landaumoves, wavemoves=wavemoves, wavemoves1=wavemoves1, wavemoves2=wavemoves2, waveorder=waveorder, latticesums=latticesums, latticemoves=latticemoves, pairglobal=pairglobal, productsglobal=productsglobal, movesglobal=movesglobal, cubic1=cubic1, cubicsums=cubicsums, cubicmoves=cubicmoves, fieldmoves=fieldmoves, gatedmoves=gatedmoves, invariants=invariants, second=second, third=third, density=density, densitymoves=densitymoves, ordered=ordered, orderedmoves=orderedmoves, pair=pair, finepair=finepair, products=products, octupole=octupole, fourth=fourth, long=long, cubic=cubic, chain=chain, ownmoves=ownmoves, gates=gates, partners=partners, partnersum=partnersum, partnervec=partnervec, partnerlong=partnerlong, round4=round4, tensormoves=tensormoves)


ORB = {}


def orbital(c, first, G):
    """terms that depend on the electron and on the wave it fills: factors of an orbital (amp) and shifts of its phase (phase)"""
    off = jnp.asarray(~np.eye(c.n, dtype=bool))

    def base(z):
        d, r2 = c.nearest(z[:, None] - z[None])
        r = jnp.sqrt(jnp.where(off, r2, 1.0))
        g = jnp.where(off & (r < c.rc), 1.0, 0.0)[..., None] * radial(r, c.rc, G, first)
        h = g.sum(1)
        return h - h.mean(0), jnp.einsum('ijl,ija->ila', g, d), jnp.einsum('ijl,ija,ijb->ilab', g, d, d)

    iu = np.triu_indices(G)
    e = lambda q: (q**2).sum(-1)[:, None, :, None] / 4  # energy of the wave over the Fermi energy
    pw = lambda f, q, ps: jnp.concatenate([f * e(q) ** k for k in ps], -1)
    amph = lambda z, q: (pw(jnp.broadcast_to(base(z)[0][None, :, None], (q.shape[0], len(z), q.shape[1], G)), q, (1, 2, 3)), None)
    amphh = lambda z, q: (pw(jnp.broadcast_to((base(z)[0][:, iu[0]] * base(z)[0][:, iu[1]])[None, :, None], (q.shape[0], len(z), q.shape[1], len(iu[0]))), q, (1, 2)), None)
    phasev = lambda z, q: (None, pw(jnp.einsum('owa,ila->oiwl', q, base(z)[1]), q, (1, 2, 3)))
    ampQ = lambda z, q: (pw(jnp.einsum('owa,ilab,owb->oiwl', q, base(z)[2], q), q, (0, 1, 2)), None)

    def ampvv(z, q):
        u = jnp.einsum('owa,ila->oiwl', q, base(z)[1])
        return pw(u[..., iu[0]] * u[..., iu[1]], q, (0, 1)), None

    def phaseQv(z, q):
        h, v, Q = base(z)
        t = jnp.einsum('owa,ilab,imb->oiwlm', q, Q, v)
        t = t.reshape(*t.shape[:3], -1)
        u = jnp.einsum('owa,ila->oiwl', q, v)
        hv = (u[..., None] * h[None, :, None, None]).reshape(*u.shape[:3], -1)
        return None, pw(jnp.concatenate([t, hv], -1), q, (1,))

    def phaseT(z, q):  # third order in the wave: q.T.q q
        d, r2 = c.nearest(z[:, None] - z[None])
        r = jnp.sqrt(jnp.where(off, r2, 1.0))
        g = jnp.where(off & (r < c.rc), 1.0, 0.0)[..., None] * radial(r, c.rc, G, first)
        u = jnp.einsum('owa,ija->oiwj', q, d)
        return None, jnp.einsum('oiwj,ijl->oiwl', u**3, g)

    return dict(amph=amph, amphh=amphh, phasev=phasev, ampQ=ampQ, ampvv=ampvv, phaseQv=phaseQv, phaseT=phaseT)


def extended(instance, p, hooks):
    """log|psi| with extra terms: hooks: list of (round, function); eps: list of coefficients, one array for each hook. A copy of state.py with the hooks; the last round number is the final coordinates"""
    q = instance['params']
    nup, n, rs = int(q['N_up']), int(q['N_up']) + int(q['N_dn']), float(q['rs'])
    c = Cell(instance['lattice'], n)
    src = open(os.path.join(HERE, '..', 'state.py')).read()
    body = src[src.index('def build(instance):') : src.index('    f = jax.vmap(single')]
    body = body.replace('def build(instance):', 'def build_ext(instance, hook):').replace('def single(p, x):', 'def single(p, x, eps):')
    body = body.replace('        for s in range(rounds):\n            d, r2', '        for s in range(rounds):\n            z_in = z\n            d, r2').replace('            z = z + move\n', '            U, more = hook(s, z_in, U, eps)\n            z = z + move + more\n')
    body = body.replace("        if 'lattice' in p:  # where", "        U, _ = hook(rounds, z, U, eps)\n        if 'lattice' in p:  # where") + '    return single\n'
    line = "a = z[lo:hi] @ jnp.moveaxis(q, -1, -2) + w[..., c.dim][:, None]\n"
    assert body.count(line) == 1
    body = body.replace(line, line + "            fac, ph = hook('orb', z[lo:hi], q, eps)\n            a = a + ph\n").replace("rows.append((jnp.cos(a) * share).sum(-1).T)", "rows.append((jnp.cos(a) * share * fac).sum(-1).T)").replace("jnp.sin(a) * share, q))", "jnp.sin(a) * share * fac, q))")
    assert body.count('* fac') == 2
    assert body.count('hook(') == 3 and 'z_in = z\n' in body
    space = dict(globals())
    exec(body, space)

    def hook(s, z, U, eps):
        move = 0.0
        if s == 'orb':
            fac, ph = 1.0, 0.0
            for (r, f), e in zip(hooks, eps):
                if r == 'orb':
                    A, B = f(z, U)
                    fac = fac + (0.0 if A is None else A @ e)
                    ph = ph + (0.0 if B is None else B @ e)
            return fac, ph
        for (r, f), e in zip(hooks, eps):
            if r == s:
                a, b = f(z)
                if a is not None:
                    U = U + a @ e
                if b is not None:
                    move = move + b @ e
        return U, move

    return space['build_ext'](instance, hook)


if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    E, Ns = Engine(inst, p), int(sys.argv[2])
    S = E.rounds
    star = (np.stack(np.meshgrid(*[np.arange(-2, 3)] * E.dim, indexing='ij'), -1).reshape(-1, E.dim)[1:] @ (2 * np.pi * np.linalg.inv(p['lattice']).T)) if 'lattice' in p else None
    if star is not None:
        size = np.where(star.any(1), (star**2).sum(1), np.inf)
        star = star[(size < 1.35 * size.min()) & np.array([tuple(v) > (0,) * E.dim for v in np.round(star, 6).tolist()])]
    fam = families(E.cell, int(p['first']), min(5, p['e0'].size), star, p.get('lattice'))
    orb = orbital(E.cell, int(p['first']), min(5, p['e0'].size))
    without = [k[2:].split(',') for k in sys.argv[3:] if k.startswith('--')]  # --f,m: as if the state didn't have these numbers
    sys.argv = [k for k in sys.argv if not k.startswith('--')]
    keep = np.ones(E.size, bool)
    for k in sum(without, []):
        keep[E.where[k]] = False
    names = sys.argv[3:] or [f'{k}@{r}' for k in fam for r in ((0, S) if fam[k](jnp.zeros((E.n, E.dim)) + jnp.arange(E.n)[:, None] * 0.37)[1] is None else (0, S - 1))]
    x, tau = s['x'], float(s['tau'])
    X, Y, e, O, dO, dd = [], [], [], [], [], []
    for i in range(int(np.ceil(Ns / len(x)))):
        x, _, a = E.sample(p, x, tau, 12, 500 + i)
        y, _, _ = E.sample(p, x, tau, 1, 9000 + i)
        o = E.run(p, x, 2)[3][:, keep]
        X.append(x), Y.append(y), e.append(E.energy(p, x)[0]), O.append(o), dO.append(E.run(p, y, 2)[3][:, keep] - o), dd.append(((y - x) ** 2).mean())
    X, Y, e, O, dO = map(np.concatenate, (X, Y, e, O, dO))
    t2, N, n = 2 * np.mean(dd), len(e), E.n
    med = np.median(e)
    w = 8 * np.median(abs(e - med))
    e = np.clip(e, med - w, med + w)
    print('samples', N, 'E %.2f +- %.2f sd %.1f' % (e.mean() / n * 1e6, e.std() / N**0.5 / n * 1e6, e.std() / n * 1e6), flush=True)

    def solve(O, dO, cut=1e-7):
        O = O - O.mean(0)
        F, D = -(e - e.mean()) @ O / N, dO.T @ dO / N / t2
        sc = np.sqrt(np.diag(D)) + 1e-300
        w, v = np.linalg.eigh(D / sc / sc[:, None])
        g, ok = v.T @ (F / sc), w > cut * w.max()
        noise = e.var() / N * np.sum((((O / sc) @ v)[:, ok] ** 2).mean(0) / w[ok])
        return np.sum(g[ok] ** 2 / w[ok]) / n * 1e6, noise / n * 1e6

    g0, n0 = solve(O, dO)
    print('own numbers: still to gain %.2f, noise %.2f' % (g0, n0), flush=True)
    for name in names:
        t = time.time()
        hooks = [('orb', orb[k.split('@')[0]]) if k.endswith('@orb') else (int(k.split('@')[1]), fam[k.split('@')[0]]) for k in name.split('+')]
        shape = [next(a for a in (jax.eval_shape(f, jnp.zeros((n, E.dim)), jnp.zeros((3, 1, E.dim))) if r == 'orb' else jax.eval_shape(f, jnp.zeros((n, E.dim)))) if a is not None).shape[-1] for r, f in hooks]
        f = extended(inst, p, hooks)
        g = jax.jit(lambda X: jax.lax.map(lambda x: jnp.concatenate(jax.grad(lambda eps: f(p, x, eps)[1])([jnp.zeros(k) for k in shape])), X, batch_size=16))
        C, C1 = (np.concatenate([np.asarray(g(Z[i : i + 1024])) for i in range(0, N, 1024)]) for Z in (X, Y))
        ok = C.std(0) > 1e-9
        C, C1 = C[:, ok], C1[:, ok]
        g1, m = solve(np.concatenate([O, C], 1), np.concatenate([dO, C1 - C], 1))
        print('%-28s %3d terms: gain %.2f, of which noise %.2f   t %.0f' % (name, C.shape[1], g1 - g0, m - n0, time.time() - t), flush=True)
