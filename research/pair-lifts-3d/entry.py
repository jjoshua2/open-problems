"""Write the leaderboard entry folder of one state with pair lifts, from data/ and the verifier's files.
python entry.py cell commit out_root core_hours "energy json files" logpsi-check.txt "score json files, or empty"      cell: 14_4 is 14 electrons at rs 4"""
import hashlib, json, os, sys, numpy as np
cell, commit, root, hours, own, check, scores = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5].split(), sys.argv[6], sys.argv[7].split()
here = os.path.dirname(os.path.abspath(__file__)); N, rs = cell.split("_"); name = f"sc_{N}_P_{int(N) // 2}_{int(N) // 2}_{rs}"; rel = f"qmbl-heg3d-pair-lifts/weights/{name}/params.npz"; fork = "https://github.com/jjoshua2/open-problems"; date = os.environ.get("DATE", "2026-12-24")
listed = {"14_3": (-73388.96, 13.9), "14_4": (-82065.12, 10.2), "14_6": (-74066.86, 7.1), "14_7": (-68578.33, 5.8), "14_8": (-63483.05, 4.6), "14_9": (-58937.01, 3.5), "54_15": (-40175.02, 1.2), "54_7.5": (-65324.62, 2.4), "54_4": (-82132.78, 4.5), "54_3": (-74800.38, 7.5)}[cell]
older = {"14_3": (237, -74040.6), "14_4": (238, -82602.7), "14_6": (239, -74436.1), "14_7": (240, -68903.2), "14_8": (241, -63783.0), "14_9": (242, -59203.9)}.get(cell)
runs = [json.load(open(f)) for f in own]; w = np.array([r["samples"] for r in runs], float); e = np.array([r["energy"] for r in runs]); E = (w * e[:, 0]).sum() / w.sum(); S = np.sqrt(((w * e[:, 1])**2).sum()) / w.sum(); n = int(w.sum())
W = np.load(f"{here}/../../{rel}"); numbers = sum(np.size(W[k]) for k in W.files); classes = W["lift"].size; reach, lifts, empty = {39: (8, 1694, 86), 69: (6, 6468, 66)}[classes]
score = [json.load(open(f)) for f in scores]; row = lambda s: f"| {s['seed']} | {s['n_samples']:,} | {s['energy_per_site'] * 1e6:.1f} ± {s['sigma_per_site'] * 1e6:.1f} | {s['status']}{', qualified' if s['qualified'] else ', not qualified'} | {'; '.join(f"{g['name']} {g['status']} ({g['detail'].replace('|', '&#124;')})" for g in s['gates'] if g['status'] != 'pass') or 'none'} |"
out = f"{root}/submissions/HEG3D/{name}/{date}_jjoshua2_pair-lifts"; os.makedirs(out, exist_ok=True)
verifier = "**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. `logpsi-check` passes." if not score else f"Our runs of the verifier's `score` (v1.14.3, default settings{'' if all(s['n_samples'] >= 65536 for s in score) else ' except the number of samples'}, CPU):\n\n| seed | samples | energy | status | gates that did not pass outright |\n|---|---|---|---|---|\n" + "\n".join(map(row, score)) + ("" if all(s["n_samples"] >= 65536 for s in score) else "\n\nThis run is shorter than the official 65,536 samples.")
carried = {"54_4": " The coefficients of the lifts started from our state at rs 15.", "54_3": " The coefficients of the lifts started from our state at rs 4.", "54_7.5": " The coefficients of the lifts started from our state at rs 4."}.get(cell, "")
replaces = "" if older is None else f"\nThis state is meant to replace our earlier one for the same instance, PR {older[0]} ({older[1]:.1f}), which has no lifts.\n"
open(out + "/README.md", "w").write(f"""# Pair lifts on HEG3D/{name}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy {E:.1f} ± {S:.1f}, from our own sampling. The listed variational value is {listed[0]:.1f} ± {listed[1]:.1f}.
{replaces}
**State.** A Slater-Jastrow-backflow state times a sum over correlated two-electron excitations, {numbers} numbers in all:

    psi(x) = exp(U(x)) D_up(y) D_down(y) [1 + sum over lifts c_class R_up(a -> A) R_down(b -> B)],   A + B = a + b

- In a lift, an up electron goes from an occupied plane wave a to an empty one A while a down electron goes from b to B, and the total momentum stays the same. R(a -> A) is the ratio of the Slater determinant with wave a replaced by A to the original one, at backflow coordinates y.
- All {lifts:,} lifts with an energy A² + B² - a² - b² up to {reach} (in units of (2π/L)²) are included. They use {empty} empty waves. Lifts related by symmetry share one coefficient, which leaves {classes} numbers. A class is the lift energy, the four shells, the momentum transfer and whether a + b = 0.
- The sum changes where the state is zero, which pair functions cannot do.
- U holds pair functions (periodic, with the cusps 1/2 and 1/4 per bohr), charge and spin density shells, and capped three-electron terms (vector and quadrupole sums over neighbours).

**Training.** Newton steps on the energy (`newton.py`) on a CPU, all parameters together. The curvature is taken from gradients of the parameter derivatives, which stays accurate for parameters that move the zeros. The step length is checked by reweighting. The start was our earlier state without lifts, which itself started from the Slater-Jastrow-backflow state of [patunz's entry](https://github.com/quantum-many-body-leaderboard/open-problems/tree/main/submissions/HEG3D/{name}/2026-12-09_patunz_sjb) (Apache-2.0).{carried}

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-lifts/state.py` is the log psi for the verifier (JAX, double precision), `research/pair-lifts-3d/` holds the C++ engine used for training and sampling, the refit and the raw results. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from {n:,} samples of our own C++ sampler (`energy.py`), {len(runs)} run{'s' if len(runs) > 1 else ''}, with the parameters fixed and fresh seeds. The estimator is the local energy. The error bar comes from the spread of the chain means. The raw output is in `log.txt`.

{verifier}

## Checks

- `op_verify.py logpsi-check` passes on 64 configurations, against the C++ engine.
- The gradients and Laplacian of the lifts in the engine match automatic differentiation of the JAX version (`test_lifts.py`).
- `state.py` has its own rules for some derivatives, which make the kinetic energy much cheaper. `check.py` next to it compares them with plain automatic differentiation: gradient and Laplacian agree to rounding.

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
""")
lines = ["Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.", "", "== own measurement (energy.py): microhartree per electron; energy is [mean, standard error] =="] + [json.dumps(r) for r in runs] + ["", "== op_verify.py logpsi-check (verifier v1.14.3) ==", open(check).read().strip()]
for f, s in zip(scores, score): lines += ["", f"== op_verify.py score: {os.path.basename(f)} ==", open(f[:-5] + ".log").read().strip(), json.dumps({k: s[k] for k in ("energy_per_site", "sigma_per_site", "variance_total", "n_samples", "n_chains", "seed", "status", "qualified", "state_hash", "verifier")}), json.dumps([[g["name"], g["status"], g["detail"]] for g in s["gates"]]), json.dumps(s["physics_gates"])]
open(out + "/log.txt", "w").write("\n".join(lines) + "\n")
open(out + "/metadata.yaml", "w").write(f"""system: "Pair lifts on Slater-Jastrow-backflow (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude Opus 5.6"
harness: "Claude Code"
instance: "HEG3D/{name}"
energy_per_site: {E * 1e-6:.8f}
sigma_per_site: {S * 1e-6:.8f}
sigma_method: "chains"
samples: {n}
state:
  framework: "jax"
  entry_point: "qmbl-heg3d-pair-lifts/state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "{fork}/tree/{commit}"
  checkpoint_url: "{fork}/raw/{commit}/{rel}"
  checkpoint_sha256: "{hashlib.sha256(open(f'{here}/../../{rel}', 'rb').read()).hexdigest()}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hours}
  notes: "Rough estimate of training and our own measurement. Verifier runs, tests and discarded runs are not counted."
paper: null
date: "{date}"
""")
print(out, f"{E:.1f} +- {S:.1f}", "below listed by", f"{listed[0] - E:.0f}")
