"""All electrons of an atom or molecule: Hartree-Fock determinants (pyscf) whose s functions get the right slope at the nucleus,
times a trained Jastrow factor of pair and nucleus terms with short and long lengths. params: C0, C1 the occupied orbitals of each spin, w the weights of `features`."""
import math
import jax
import jax.numpy as jnp
import numpy as np

from qrec_verify import atoms

POW = [(a, b, c) for c in (0, 2, 3) for a in range(4) for b in range(a + 1) if 0 < a + b + c <= 4 and a > 0]
SHORT = [(1, 0, 2), (1, 1, 0), (1, 1, 2)]


def cusped(exps, coeff, Z):
    """Radial s functions sum c exp(-a r^2) fitted by functions with f'(0) = -Z f(0): (1 + (z - Z) r) e^(-z r) and r^2 e^(-z r)."""
    r = np.concatenate([np.geomspace(1e-4 / Z, 1.0 / Z, 300), np.geomspace(1.0 / Z, 25.0, 900)[1:]])
    z = np.geomspace(0.9, 3.0 * Z, 14)                                # slower tails would leave a false bump far out
    A = np.concatenate([(1 + (z - Z) * r[:, None]) * np.exp(-z * r[:, None]), r[:, None] ** 2 * z ** 2 * np.exp(-z * r[:, None])], 1)
    g = np.exp(-np.asarray(exps) * r[:, None] ** 2) @ np.asarray(coeff)
    w = r * np.sqrt(np.gradient(r))                                   # squared: r^2 dr
    M, y = A * w[:, None], g * w[:, None]
    size = np.linalg.norm(M, axis=0)
    c = np.linalg.lstsq(M / size, y, rcond=1e-10)[0] / size[:, None]
    err = np.linalg.norm(M @ c - y, axis=0) / np.linalg.norm(y, axis=0)
    return z, c, err


def ao_fn(pm, charges, report=None):
    """atoms.ao_fn with the s functions of every nucleus replaced by their cusped fits."""
    c0, c1, c2 = math.sqrt(1 / (4 * math.pi)), math.sqrt(3 / (4 * math.pi)), math.sqrt(15 / (4 * math.pi))
    shells = []
    for i in range(pm.nbas):
        l, co = int(pm.bas_angular(i)), np.asarray(pm._libcint_ctr_coeff(i))
        if l == 0:
            z, c, err = cusped(pm.bas_exp(i), co, float(charges[pm.bas_atom(i)]))
            if report is not None:
                report.append(float(err.max()))
            shells.append((0, np.asarray(pm.bas_coord(i)), z, c, float(charges[pm.bas_atom(i)])))
        else:
            shells.append((l, np.asarray(pm.bas_coord(i)), np.asarray(pm.bas_exp(i)), co, 0.0))

    def f(r):
        out = []
        for l, centre, exps, coeff, Z in shells:
            d = r - jnp.asarray(centre)
            q = jnp.sum(d * d)
            if l == 0:
                s = jnp.sqrt(q)
                e = jnp.exp(-exps * s)
                out.append(c0 * (jnp.concatenate([(1 + (exps - Z) * s) * e, q * exps ** 2 * e]) @ jnp.asarray(coeff)))
                continue
            rad = jnp.exp(-jnp.asarray(exps) * q) @ jnp.asarray(coeff)
            ang = (c1 * d if l == 1 else
                   c2 * jnp.stack([d[0] * d[1], d[1] * d[2], (3 * d[2] ** 2 - q) / (2 * math.sqrt(3)), d[0] * d[2], (d[0] ** 2 - d[1] ** 2) / 2]))
            out.append((rad[:, None] * ang[None, :]).reshape(-1))
        return jnp.concatenate(out)
    return f


def features(inst):
    """x (N, 3) -> (the fixed cusp part, linear features)."""
    mol = atoms.molecule_of(inst)
    n, up = mol.n, mol.n_up
    R, Z = jnp.asarray(mol.atoms), np.asarray(mol.charges, float)
    kind = np.unique(Z, return_inverse=True)[1]
    top = Z.max()
    scales = [1.5] + [a for a in (0.4, 0.1) if a > 0.8 / top and top > 2]
    i, j = np.triu_indices(n, 1)
    same = (i < up) == (j < up)
    cusp = jnp.asarray(np.where(same, 0.25, 0.5))
    norm = lambda d: jnp.sqrt(jnp.sum(d * d, -1))

    def f(x):
        rij = norm(x[i] - x[j])
        d2 = jnp.sum((x[:, None] - R[None]) ** 2, -1)
        fixed = jnp.sum(cusp * rij / (1 + max(1.0, top / 6) * rij))
        out = []
        for z, a in enumerate(scales):
            s = rij / (rij + a)
            out += [jnp.sum(jnp.where(m, s ** k, 0.0)) for k in range(2, 6 if z == 0 else 4) for m in (same, ~same)]
            g = d2 / (d2 + a ** 2)
            out += [jnp.sum(jnp.where(kind[None] == q, g ** k, 0.0)) for q in range(kind.max() + 1) for k in range(1, 5 if z == 0 else 3)]
        return fixed, jnp.stack(out)
    return f, n, up


def build(inst):
    from make import basis_molecule
    pm, mol = basis_molecule(inst)
    phi, (feat, n, up) = jax.vmap(ao_fn(pm, mol.charges)), features(inst)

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
