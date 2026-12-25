"""Writes the QMBL entry folder of one cell from the measured energies and the verifier's files.
usage: entry.py cell commit out_root core_hours own.txt logpsi-check.txt "score1.json score2.json"
  cell: name of the instance, sc_14_P_7_7_1; own.txt: output lines of engine/energy, one per run, with "samples M seed S" at the end, or - if the energy comes from the runs of the verifier"""
import hashlib, json, os, pathlib, sys
import numpy as np

cell, commit, root, hours, own, check, scores = sys.argv[1:7] + [sys.argv[7].split()]
here = pathlib.Path(__file__).resolve().parent; top = here.parent.parent; fork = "https://github.com/jjoshua2/open-problems"
lattice, N, _, up, down, rs = cell.split("_"); rel = f"qmbl-heg3d-pair-amplitude/weights/{cell}/params.npz"
info = json.load(open(here / "results/cells.json"))[cell]                       # listed: best listed value and its error, exact: value, error and source, hf: energy of the plane-wave determinant
date = info.get("date", "2026-12-24"); score = [json.load(open(f)) for f in scores]; scored = own == "-"                 # large cells: the energy comes from our runs of the verifier alone
rows = [] if scored else [l.split() for l in open(own)]
e, s, n = (np.array(x) for x in (([r["energy_per_site"] for r in score], [r["sigma_per_site"] for r in score], [r["n_samples"] for r in score]) if scored else
                                 ([float(r[2]) for r in rows], [float(r[4]) for r in rows], [int(r[r.index("samples") + 1]) for r in rows])))
w = 1 / s**2; E = (w * e).sum() / w.sum(); S = w.sum()**-.5; W = np.load(top / rel); numbers = sum(np.count_nonzero(np.triu(W[k])) if k in "vaz" else np.count_nonzero(W[k]) for k in W.files); has = lambda k: k in W.files and np.count_nonzero(W[k]) > 0; three, like = has("r"), has("m")
known = ""                          # what is known about the exact energy, if anything
if info.get("exact"):
    exact, blur, source = info["exact"]; ec = info["hf"] - exact; miss = lambda x: 100 * (x - exact) / ec
    known = f" {source} {exact:.6f} ± {blur:.6f}, so this state misses {miss(E):.2f} ± {100 * (S**2 + blur**2)**.5 / ec:.2f}% of the correlation energy and the listed one {miss(info['listed'][0]):.1f}%."
configs = json.loads("{" + open(check).read().split("{", 1)[1])["n"]; big = int(N) > 60
crowd = "Chains that start with all electrons in a box of a tenth or a fifth of the cell edge spread over the cell and reach the weight of ordinary positions" if big else "Chains that start with all electrons in a box of a tenth to a half of the cell edge leave it at once and do not come back"
capped = " Their sum U3 enters as c N tanh(U3 / (c N)) with c = 0.2. In ordinary positions this changes little, but in a crowd of M electrons U3 would grow like M³ and the Coulomb repulsion only like M², and from about 100 electrons on that gives crowds false weight." if "cap" in W.files and W["cap"] > 0 else ""
gates = lambda s: "; ".join(f"{g['name']} {g['status']} ({g['detail'].replace('|', '&#124;')})" for g in s["gates"] if g["status"] != "pass") or "none"
table = "\n".join(f"| {s['seed']} | {s['n_samples']:,} | {s['energy_per_site']:.6f} ± {s['sigma_per_site']:.6f} | {s['status']}{', qualified' if s['qualified'] else ', not qualified'} | {gates(s)} |" for s in score)
theory = info["training"] == "none"                                             # a state written from theory alone
few, law = info.get("collective"), info.get("law")                              # samples, if one step in the collective numbers was all the training; cells of a law that made the state without samples of this cell
random_phase = f"Random-phase theory for this cell and density gives every number of the state, with nothing fitted: `python3 theory/derive.py {info.get('command')}`, a few minutes on one CPU core."
if info.get("made"):
    made = info["made"]
elif theory:
    made = f"**Nothing was trained.** Every number comes from random-phase theory for this cell and density: `python3 theory/derive.py {info['command']}` writes the state in seconds to minutes on one CPU core. No number was fitted, to this cell or to any other."
elif law:
    made = f"**Theory and a law from smaller cells, nothing trained here.** {random_phase} What this theory misses is the same in cells of every size: all terms of one kind are multiplied by a smooth function of the wave number that is close to 1 and moves away from it like the square root of rs. These functions have about 80 numbers in all, learned from {law} (`research/gas-pair-amplitude/collective`, `law.txt`). No sample of this cell was used to make the state."
elif few:
    made = f"**Theory, then one step in 40 numbers.** {random_phase} Then all terms of one kind are multiplied by a common smooth function of the wave number close to 1. These functions have 40 numbers in all, and one Newton step on the energy from {few:,} samples sets them (`research/gas-pair-amplitude/collective`{info.get('step', '')})."
else:
    made = f"**Training.** {info['training']} Newton steps on the energy, with a curvature that stays finite at the zeros of the state, on 4 CPU cores. The share of a model curvature and the length of each step are chosen on independent walkers."
measured = "`energy_per_site` comes from our runs of the verifier in this table, with the parameters fixed before." if scored else f"`energy_per_site` comes from {n.sum():,} samples of our own C++ sampler in {len(n)} run{'s' if len(n) > 1 else ''}, with the parameters fixed and fresh seeds. The error bar comes from the spread of the chain means. The chains sample psi² times a smooth factor that favours the zeros of the state, and the energy is reweighted."
out = f"{root}/submissions/HEG3D/{cell}/{date}_jjoshua2_pair-amplitude"; os.makedirs(out, exist_ok=True)
short = "" if min(s["n_samples"] for s in score) >= 65536 else "\nRuns with fewer than 65,536 samples are shorter than the official ones.\n"; polar = down == "0"; lifts = "" if polar else "\n- Lifts: two electrons of opposite spin go from k, l inside the Fermi sea to K, L outside, K + L = k + l. One number for each class of lifts, for the lowest excitation energies only. The polynomial of the other terms is worst there."
if like: lifts += "\n- Lifts of two electrons of equal spin over the Fermi surface, k, l to K, L with K + L = k + l, one number for each class: sum over the pairs {k, l} of m_c [R(K <- k) R(L <- l) - R(L <- k) R(K <- l)] / N, R: ratio of the determinants with one orbital replaced."
motion = "" if not three else "\n- Motion of three electrons: X_i also gets the sum over j of r_ff' H_ij^f (V_i^f' - V_j^f'), with H_ij^f = sum over G in star f of g g cos(G.r_ij) / N, V_i^f = sum over j and G in f of g sin(G.r_ij) / N, g = G/|G|. Electron i follows a neighbour j that is itself pushed aside by a third electron. The wave equation gives the size of this term without a fitted number, " + info.get("motion", "`theory/motion.py`.")
open(out + "/README.md", "w").write(f"""# Pair amplitude to second order{" and a motion of three electrons" if three else ""} on HEG3D/{cell}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies are hartree per electron, errors one standard error.

Energy {E:.7f} ± {S:.7f}, from {'our run of the verifier' if scored else 'our own sampling'}. The best listed value is {info['listed'][0]:.7f} ± {info['listed'][1]:.7f}.{known}{info.get('note', '')}

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, order 2 has two terms: d d' is the correlated motion of two electrons, d² + d'² is a second-order backflow. Ring theory also gives the share of the correlation energy that each term takes, with no fitted number, and says that the two second-order terms are what the usual states lack most in the dense gas.{" From rs 5 up the next ingredient is a motion of three electrons." if three else ""}

**State.** {numbers} numbers in all:

    psi = exp(U) {'det' if polar else 'det_up det_down'} (1 + P{' + lifts' if like else ''})

- U: contact terms with the slopes 1/2 and 1/4 per bohr, pair functions as sums of plane waves, and three-electron terms (squares of neighbour sums).{capped}
- Orbital k of electron i: exp(i k.X_i - k.Z_i.k). X_i is the backflow coordinate, the tensor Z_i its second order.{motion}
- P: correlated motion of all pairs, sum over i < j of tau_ab(r_ij) d_a d_b acting on the determinants.{lifts}

{'' if polar else 'Like and unlike spins have their own numbers. '}The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

{made}

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory, the C++ engine used for training and sampling and a README with all results. The JAX state hands the verifier its gradient and Laplacian in closed form through a derivative rule. That is several times faster than plain automatic differentiation and agrees with it to rounding (`check.py`). Code and checkpoint are Apache-2.0.

## Measurement

{measured}

Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
{table}
{short}
## Checks

- `op_verify.py logpsi-check` passes on {configs} configurations, against the C++ engine.
- The derivatives of the engine agree with finite differences (`engine/test.cpp`).
- The local energies of the engine and of the verifier's own Hamiltonian agree on these configurations: the largest difference is {info['paired']} per electron.
- {crowd} (`engine/crowd.cpp`), so no weight hides in crowded positions.

## AI involvement

Claude Opus 5.6 in Claude Code found the terms, wrote the code, {'derived' if theory or law else 'trained'} the state and measured it. The account owner set the goal and the general direction.
""")
lines = ["Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.", ""] + ([] if scored else ["== own measurement (engine/energy): hartree per electron, variance per electron =="] + [l.rstrip() for l in open(own)] + [""]) + ["== op_verify.py logpsi-check (verifier v1.14.3) ==", open(check).read().strip()]
for f, s in zip(scores, score):
    lines += ["", f"== op_verify.py score, seed {s['seed']} ==", open(f[:-5] + ".log").read().strip(), json.dumps({k: s[k] for k in ("energy_per_site", "sigma_per_site", "variance_total", "n_samples", "n_chains", "seed", "status", "qualified", "state_hash", "verifier")}),
              json.dumps([[g["name"], g["status"], g["detail"]] for g in s["gates"]]), json.dumps([{k: g[k] for k in ("name", "pass", "detail") if k in g} for g in s["physics_gates"]])]
open(out + "/log.txt", "w").write("\n".join(lines) + "\n")
open(out + "/metadata.yaml", "w").write(f"""system: "Pair amplitude to second order with lifted pairs{' and three-electron motion' if three else ''} (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude Opus 5.6"
harness: "Claude Code"
instance: "HEG3D/{cell}"
energy_per_site: {E:.8f}
sigma_per_site: {S:.8f}
sigma_method: "chains"
samples: {n.sum()}
state:
  framework: "jax"
  entry_point: "qmbl-heg3d-pair-amplitude/state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "{fork}/tree/{commit}"
  checkpoint_url: "{fork}/raw/{commit}/{rel}"
  checkpoint_sha256: "{hashlib.sha256(open(top / rel, 'rb').read()).hexdigest()}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hours}
  notes: "Rough estimate of {'deriving the state' if theory or law else 'training'}{'' if scored else ' and our own measurement'}. Verifier runs, tests and discarded runs are not counted."
paper: null
date: "{date}"
""")
print(out, f"{E:.7f} +- {S:.7f}", f"below listed by {(info['listed'][0] - E) * 1e6:.0f} uHa", known)
