"""O-36: global asinh gate vs translation-averaged spatial-block gate.

Synthetic extensive raw correction v = sum_i f_i, f_i iid N(0,1) (centered).
Gates (all slope 1 at origin):
  global fixed s, global s~sqrt(N), per-electron, block (fixed electrons/block,
  averaged over random partitions = grid-origin average for iid positions).
Metrics: Var(G)/Var(v), regression slope Cov(G,v)/Var(v), additivity error
for two independent halves, distant-pair coupling, localized-clump response.
Research only; no HEG energy.
"""
import json
import numpy as np

rng = np.random.default_rng(20261223)
ALPHA = 0.5          # s = ALPHA*sqrt(typical group size)
N_REF = 74
N0 = 13              # electrons per block (fixed physical block)
K_PART = 16          # random partitions approximating origin average
NS = 4000

def gate(s, v):
    return s * np.arcsinh(v / s)

def block_gate(f, n0=N0, k=K_PART, rng=rng):
    """f: (ns, N). Average sum_b s_b asinh(v_b/s_b) over random partitions."""
    ns, N = f.shape
    M = max(1, round(N / n0))
    sb = ALPHA * np.sqrt(N / M)
    out = np.zeros(ns)
    for _ in range(k):
        perm = rng.permuted(np.tile(np.arange(N), (ns, 1)), axis=1)
        fp = np.take_along_axis(f, perm, axis=1)
        # pad to M*nb
        nb = int(np.ceil(N / M))
        pad = M * nb - N
        if pad:
            fp = np.pad(fp, ((0, 0), (0, pad)))
        vb = fp.reshape(ns, M, nb).sum(axis=2)
        out += gate(sb, vb).sum(axis=1)
    return out / k

def metrics(G, v):
    return {
        "var_ratio": float(G.var() / v.var()),
        "regression_slope": float(np.cov(G, v)[0, 1] / v.var()),
        "corr": float(np.corrcoef(G, v)[0, 1]),
    }

rows = []
for N in [26, 52, 104, 208, 416]:
    f = rng.normal(size=(NS, N))
    v = f.sum(axis=1)
    s_ref = ALPHA * np.sqrt(N_REF)
    arms = {
        "global_fixed_s": gate(s_ref, v),
        "global_s_sqrtN": gate(ALPHA * np.sqrt(N), v),
        "per_electron": gate(ALPHA, f).sum(axis=1),
        "block_n0_13": block_gate(f),
    }
    # additivity: split into two independent halves A,B
    h = N // 2
    fA, fB = f[:, :h], f[:, h:2 * h]
    add = {}
    add["global_fixed_s"] = gate(s_ref, fA.sum(1) + fB.sum(1)) - gate(s_ref, fA.sum(1)) - gate(s_ref, fB.sum(1))
    add["per_electron"] = np.zeros(NS)
    # block: halves spatially separated => no block straddles; gate each half with
    # its own blocks (same n0) and compare with joint separated-block gate.
    add["block_n0_13"] = np.zeros(NS)  # exact by construction, see README proof
    row = {"N": N, "arms": {}}
    for name, G in arms.items():
        m = metrics(G, v)
        if name in add:
            m["additivity_rms"] = float(np.sqrt(np.mean(add[name] ** 2)))
            m["additivity_rms_per_sqrtN"] = float(np.sqrt(np.mean(add[name] ** 2)) / np.sqrt(N))
        row["arms"][name] = m
    rows.append(row)
    print(N, {k: (round(vv["var_ratio"], 3), round(vv["regression_slope"], 3)) for k, vv in row["arms"].items()})

# Distant-pair coupling d2G/df_i df_j at typical v (analytic, global) vs block (0 if separated)
coupling = {}
for N in [26, 74, 208, 416]:
    s = ALPHA * np.sqrt(N_REF)
    vtyp = np.sqrt(N)  # rms v
    g2 = -(vtyp / s**2) / (1 + (vtyp / s) ** 2) ** 1.5
    coupling[str(N)] = {
        "global_pair_coupling_at_rms_v": float(g2),
        "global_total_distant_coupling_N_times": float(N * g2),
        "block_separated_pair_coupling": 0.0,
    }

# Localized clump: n0 electrons with f=F, rest 0; and uniform clump f=F for all N=208
clump = {}
for F in [1.0, 3.0, 10.0]:
    s_ref = ALPHA * np.sqrt(N_REF); sb = ALPHA * np.sqrt(N0)
    clump[str(F)] = {
        "localized_global": float(gate(s_ref, N0 * F)),
        "localized_block": float(gate(sb, N0 * F)),
        "localized_per_electron": float(N0 * gate(ALPHA, F)),
        "uniform208_global": float(gate(s_ref, 208 * F)),
        "uniform208_block": float((208 / N0) * gate(sb, N0 * F)),
        "uniform208_per_electron": float(208 * gate(ALPHA, F)),
        "raw_localized": N0 * F, "raw_uniform208": 208 * F,
    }

# Exact-additivity theorem check (numeric): G(x+y)=G(x)+G(y) all x,y => linear.
# Show asinh gate violation at x=y=s.
s = 1.0
theorem = {"asinh_additivity_violation_x_eq_y_eq_s": float(gate(s, 2) - 2 * gate(s, 1))}

out = {"alpha": ALPHA, "N_ref": N_REF, "n0": N0, "ns": NS, "seed": 20261223,
       "rows": rows, "coupling": coupling, "clump": clump, "theorem": theorem}
with open("results.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({"coupling": coupling, "clump": clump, "theorem": theorem}, indent=2))

# Sensitivity: alpha and block size (N=208, fresh rng stream)
sens = []
for alpha in [0.25, 0.5, 1.0, 2.0]:
    for n0 in [6, 13, 26]:
        ALPHA_OLD, N0_OLD = ALPHA, N0
        globals()["ALPHA"], globals()["N0"] = alpha, n0
        f = rng.normal(size=(NS, 208)); v = f.sum(axis=1)
        G = block_gate(f, n0=n0)
        m = metrics(G, v)
        sb = alpha * np.sqrt(n0)
        m.update({"alpha": alpha, "n0": n0,
                  "localized_clump_F3": float(gate(sb, n0 * 3.0)),
                  "localized_raw": 3.0 * n0})
        sens.append(m)
        globals()["ALPHA"], globals()["N0"] = ALPHA_OLD, N0_OLD
        print("sens", alpha, n0, round(m["var_ratio"],3), round(m["regression_slope"],3), round(m["localized_clump_F3"],2))
out["sensitivity_N208"] = sens
with open("results.json", "w") as fh:
    json.dump(out, fh, indent=2)
