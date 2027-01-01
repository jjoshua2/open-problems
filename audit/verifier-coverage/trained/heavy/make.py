"""make.py INSTANCE.json OUT.npz [steps] [walkers]: Hartree-Fock or band orbitals, then the Jastrow weights by stochastic reconfiguration."""
import json, sys, time
import numpy as np


def basis_molecule(inst):
    from pyscf import gto
    from qrec_verify import atoms
    mol = atoms.molecule_of(inst)
    names = [atoms.SYMBOLS[int(z) - 1] for z in getattr(mol, "all_electron", mol.charges)]
    tables = {f"{names[a]}{a}": [t["core"], [[-1 if l == "local" else int(l), [[[z, c] for p, z, c in terms if p == k - 2] for k in range(7)]]
                                             for l, terms in t["channels"].items()]] for a, t in getattr(mol, "potentials", ())}
    basis = {}
    for s in set(names):
        try:
            b = gto.basis.load("ccecp-cc-pvtz" if tables else "cc-pvtz", s)
        except Exception:
            b = gto.basis.load("cc-pvtz", s)
        basis[s] = [q for q in b if q[0] <= 2]
    pm = gto.M(atom=[(f"{s}{k}", tuple(a)) for k, (s, a) in enumerate(zip(names, mol.atoms))], unit="Bohr",
               basis={f"{s}{k}": basis[s] for k, s in enumerate(names)}, ecp=tables, spin=mol.n_up - mol.n_dn,
               charge=int(inst["params"]["charge"]), verbose=0)
    return pm, mol


def orbitals(inst):
    if inst["model"] == "Solid":
        from qrec_verify import solids, continuum as CT
        cell, screen = solids.solid_of(inst), 1.0
        m = CT._grid(8, 3)
        g2 = np.sum((m @ cell.B) ** 2, 1)
        o = np.argsort(np.round(g2, 9), kind="stable")
        m = m[o[g2[o] <= g2[o[max(27, 2 * cell.n) - 1]] * (1 + 1e-9)]]
        k = m @ cell.B
        dq = k[:, None] - k[None]
        q2 = np.sum(dq ** 2, -1)
        field = -np.where(q2 > 1e-12, 4 * np.pi / cell.volume / (q2 + screen ** 2), 0) * np.exp(-1j * dq @ cell.protons.T).sum(-1)
        _, C = np.linalg.eigh(np.diag(0.5 * np.sum(k ** 2, 1)) + field)
        return C[:, :cell.n_up], C[:, :cell.n_dn], solids.planewave_state(cell)[1]
    from pyscf import scf
    pm, mol = basis_molecule(inst)
    best = None
    for guess in ("minao", "atom", "1e"):
        mf = scf.UHF(pm)
        mf.conv_tol, mf.max_cycle, mf.init_guess = 1e-10, 200, guess
        mf.kernel()
        mf = scf.newton(mf)
        mf.kernel(mf.mo_coeff, mf.mo_occ)
        for _ in range(5):
            mo = mf.stability()[0]
            if np.allclose(mo[0], mf.mo_coeff[0]) and np.allclose(mo[1], mf.mo_coeff[1]):
                break
            mf.kernel(mo, mf.mo_occ)
        if mf.converged and (best is None or mf.e_tot < best.e_tot - 1e-9):
            best = mf
    c = [a[:, o > 0] for a, o in zip(best.mo_coeff, best.mo_occ)]
    return c[0], c[1], float(best.e_tot)


def main():
    import jax, jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    import state
    from qrec_verify import atoms, continuum as CT, solids
    inst = json.load(open(sys.argv[1]))
    steps, nw = int((sys.argv + [0] * 5)[3] or 40), int((sys.argv + [0] * 5)[4] or 1024)
    C0, C1, ehf = orbitals(inst)
    feat, n, up = state.features(inst)
    solid = inst["model"] == "Solid"
    mol = solids.solid_of(inst) if solid else atoms.molecule_of(inst)
    nf = len(jax.eval_shape(feat, jnp.zeros((n, 3)))[1])
    p = dict(C0=jnp.asarray(C0), C1=jnp.asarray(C1), w=jnp.zeros(nf), on=jnp.ones(()))
    print(inst["instance_id"], "electrons", n, "basis", C0.shape[0], "determinant energy", ehf, "features", nf, flush=True)
    np.savez(sys.argv[2].replace(".npz", "-det.npz"), **dict({k: np.asarray(v) for k, v in p.items()}, on=0.0))
    json.dump(dict(determinant=ehf), open(sys.argv[2].replace(".npz", ".json"), "w"))
    lp = state.build(inst)
    module = type("M", (), {"apply": staticmethod(lp)})()
    if solid:
        ew = mol.coulomb()
        eloc = lambda p, x: CT.local_energy_fn(module, p, mol, ew, "fwdlap")(x)
    else:
        eloc = lambda p, x: atoms.local_energy_fn(module, p, mol, "fwdlap")(x)[0]
    ch, eloc = 32, jax.jit(eloc)
    O = jax.jit(jax.vmap(lambda x: feat(x.reshape(n, 3))[1]))
    la = jax.jit(lambda p, x: jnp.real(lp(p, x)))
    # near the ground state a change exp(d . f) costs d G d / 2 with G = <grad f_i . grad f_j>, so the Newton step is -2 G^-1 cov(E, f)
    def grads(x):
        J = jax.vmap(jax.jacrev(lambda y: feat(y.reshape(n, 3))[1]))(x).reshape(x.shape[0], nf, -1)
        return jnp.einsum("aix,ajx->ij", J, J)
    grads = jax.jit(grads)

    def sweep(key, p, x, l, step, k):
        def body(c, key):
            x, l, a = c
            ks = jax.random.split(key, 5)
            e = jax.random.randint(ks[0], (x.shape[0],), 0, n)
            wide = float(mol.charges.max() + 1) ** (-jax.random.uniform(ks[4], (x.shape[0], 1))) * 2.0
            y = x.reshape(-1, n, 3).at[jnp.arange(x.shape[0]), e].add(step * wide * jax.random.normal(ks[1], (x.shape[0], 3))).reshape(x.shape)
            m = jnp.real(lp(p, y))
            ok = jnp.log(jax.random.uniform(ks[2], (x.shape[0],))) < 2 * (m - l)
            return (jnp.where(ok[:, None], y, x), jnp.where(ok, m, l), a + jnp.mean(ok)), None
        (x, l, a), _ = jax.lax.scan(body, (x, l, 0.0), jax.random.split(key, k))
        return x, l, a / k
    sweep = jax.jit(sweep, static_argnums=5)
    rng, key = np.random.default_rng(3), jax.random.PRNGKey(5)
    x = jnp.asarray(rng.random((nw, n, 3)) @ mol.A if solid else np.asarray(atoms.start_positions(rng, mol, nw)).reshape(nw, n, 3)).reshape(nw, -1)
    k = 10 * n
    step, l = (0.3 if solid else 0.35), la(p, x)
    for _ in range(12):
        key, s = jax.random.split(key)
        x, l, a = sweep(s, p, x, l, step, k)
        step *= float(np.exp(a - 0.45))
    e0 = np.concatenate([np.asarray(eloc(p, x[c:c + ch])).real for c in range(0, nw, ch)])
    print(f"start {e0.mean():.3f} +- {e0.std() / nw ** .5:.3f}", flush=True)
    F = np.zeros((0,)); t0 = time.time(); hist = []
    for t in range(steps):
        key, s = jax.random.split(key)
        x, l, a = sweep(s, p, x, la(p, x), step, k)
        step *= float(np.exp(0.5 * (a - 0.45)))
        e = np.concatenate([np.asarray(eloc(p, x[c:c + ch])).real for c in range(0, nw, ch)])
        o = np.asarray(O(x))
        med, mad = np.median(e), np.mean(np.abs(e - np.median(e)))
        ec = np.clip(e, med - 6 * mad, med + 6 * mad)
        d = o - o.mean(0)
        G = sum(np.asarray(grads(x[c:c + ch])) for c in range(0, nw, ch)) / nw
        g = d.T @ (ec - ec.mean()) / nw
        dg = np.diag(G) + 1e-12
        G = G / np.sqrt(np.outer(dg, dg))
        dw = -2 * np.linalg.solve(G + 1e-2 * np.eye(nf), g / np.sqrt(dg)) / np.sqrt(dg)
        lr = 0.7 / (1 + t / 10)
        dw *= lr * min(1, 0.5 / max(np.sqrt(np.var(d @ dw)), 1e-9))
        p["w"] = p["w"] + jnp.asarray(dw)
        hist.append(np.asarray(p["w"]))
        if t % 5 == 4 or t < 3:
            print(t + 1, f"E {e.mean():.5f} +- {e.std() / nw ** .5:.5f} (clipped {ec.mean():.5f}) sd {ec.std():.3f} acc {float(a):.2f} {time.time() - t0:.0f} s", flush=True)
            np.savez(sys.argv[2], **dict({k: np.asarray(v) for k, v in p.items()}, w=np.mean(hist[-10:], 0)))
    np.savez(sys.argv[2], **dict({k: np.asarray(v) for k, v in p.items()}, w=np.mean(hist[-10:], 0)))


if __name__ == "__main__":
    main()
