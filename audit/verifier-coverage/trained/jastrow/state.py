"""Determinants times a trained Jastrow factor, for an atom or molecule (pyscf orbitals) or a hydrogen solid (plane waves
mixed by the protons). params: C0, C1 the occupied orbitals of each spin, w the weights of `features`."""
import jax
import jax.numpy as jnp
import numpy as np

from qrec_verify import atoms, continuum as CT, solids

POW = [(a, b, c) for c in (0, 2, 3) for a in range(4) for b in range(a + 1) if 0 < a + b + c <= 4 and a > 0]


def orbitals(inst):
    """r (3,) -> values of the one-electron functions."""
    if inst["model"] == "Solid":
        cell = solids.solid_of(inst)
        m = CT._grid(8, 3)
        g2 = np.sum((m @ cell.B) ** 2, 1)
        o = np.argsort(np.round(g2, 9), kind="stable")
        m = m[o[g2[o] <= g2[o[max(27, 2 * cell.n) - 1]] * (1 + 1e-9)]]
        K = jnp.asarray(m @ cell.B)
        return lambda r: jnp.exp(1j * (K @ r))
    from make import basis_molecule
    return atoms.ao_fn(basis_molecule(inst)[0])


def features(inst):
    """x (N, 3) -> (the fixed cusp part, linear features). Features are smooth at contact."""
    solid = inst["model"] == "Solid"
    mol = solids.solid_of(inst) if solid else atoms.molecule_of(inst)
    n, up = mol.n, mol.n_up
    R = jnp.asarray(mol.protons if solid else mol.atoms)
    Z = np.ones(len(R)) if solid else np.asarray(mol.charges, float)
    kind = np.unique(Z, return_inverse=True)[1]
    i, j = np.triu_indices(n, 1)
    same = (i < up) == (j < up)
    cusp = jnp.asarray(np.where(same, 0.25, 0.5))
    if solid:
        L = float(mol.A[0, 0])
        assert np.allclose(mol.A, L * np.eye(3))
        norm = lambda d: jnp.sqrt(jnp.sum((L / np.pi * jnp.sin(np.pi * d / L)) ** 2, -1))
        a_en, a_ee = 1.5, 1.5
    else:
        norm = lambda d: jnp.sqrt(jnp.sum(d * d, -1))
        a_en, a_ee = 1.5, 1.5
    npow = 4

    def f(x):
        rij = norm(x[i] - x[j])
        s = rij / (rij + a_ee)
        fixed = jnp.sum(cusp * rij / (1 + rij))
        ee = [jnp.sum(jnp.where(m, s ** k, 0.0)) for k in range(2, 6) for m in (same, ~same)]
        d = norm(x[:, None] - R[None])                                   # (n, nuclei)
        if solid:                                                        # the protons are bare, plane waves have no cusp
            t = d / (d + a_en)
            fixed = fixed - jnp.sum(d / (1 + d))
            g = t * t
            en = [jnp.sum(t ** k) for k in range(2, 6)]
        else:                                                            # potentials without a cusp at the nucleus
            g = d * d / (d * d + a_en ** 2)
            en = [jnp.sum(jnp.where(kind[None] == q, g ** k, 0.0)) for q in range(kind.max() + 1) for k in range(1, 1 + npow)]
        gi, gj = 1 - g[i], 1 - g[j]                                      # local around a nucleus
        een = [jnp.sum(jnp.where((kind[None] == q) & m[:, None], (gi ** a * gj ** b + gi ** b * gj ** a) * (s[:, None] ** c), 0.0))
               for q in range(kind.max() + 1) for m in (same, ~same) for a, b, c in POW if not (solid and c == 0)]
        return fixed, jnp.stack(ee + en + een)
    return f, n, up


def build(inst):
    phi, (feat, n, up) = jax.vmap(orbitals(inst)), features(inst)

    def one(p, x):
        x = x.reshape(n, 3)
        v = phi(x)
        out = 0j
        for part, C in ((v[:up], p["C0"]), (v[up:], p["C1"])):
            if C.shape[1]:
                s, la = jnp.linalg.slogdet(part @ C)
                out = out + la + jnp.log(s.astype(jnp.complex128))
        fixed, lin = feat(x)
        return out + jnp.where(p["on"] > 0, fixed + lin @ p["w"], 0.0)
    return lambda p, x: jax.vmap(lambda y: one(p, y))(x)
