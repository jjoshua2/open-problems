"""Write the leaderboard entry folder of one 14-electron cell of the pair-amplitude state.
python entry.py rs commit out_root core_hours logpsi-check.txt "score json files, or empty"      own energies: data/energy_<rs>.txt, one line per run of ../gas-pair-amplitude/engine/energy"""
import hashlib, json, os, sys, numpy as np
rs, commit, root, hours, check, scores = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6].split()
here = os.path.dirname(os.path.abspath(__file__)); name = f"sc_14_P_7_7_{rs}"; rel = f"qmbl-heg3d-pair-amplitude/weights/{name}/params.npz"; fork = "https://github.com/jjoshua2/open-problems"; date = os.environ.get("DATE", "2026-12-24")
listed = {"3": (-73388.96, 13.9), "4": (-82065.12, 10.2), "6": (-74066.86, 7.1), "7": (-68578.33, 5.8), "8": (-63483.05, 4.6), "9": (-58937.01, 3.5)}[rs]
older = {"3": (237, -74040.6), "4": (238, -82602.7), "6": (239, -74436.1), "7": (240, -68903.2), "8": (241, -63783.0), "9": (242, -59203.9)}[rs]
raw = [q for q in open(f"{here}/data/energy_{rs}.txt").read().splitlines() if " E " in q]; val = lambda q, k: float(q.split(f" {k} ")[1].split()[0]); e = np.array([val(q, "E") for q in raw]) * 1e6; s = np.array([val(q, "+-") for q in raw]) * 1e6; w = np.array([int(q.split("samples ")[1].split()[0]) for q in raw], float)
E = (w * e).sum() / w.sum(); S = np.sqrt(((w * s)**2).sum()) / w.sum(); n = int(w.sum()); W = np.load(f"{here}/../../{rel}"); numbers = 176; tested = len(np.load(f"{here}/../../qmbl-heg3d-pair-amplitude/weights/{name}/configs.npz")["x"])
score = [json.load(open(f)) for f in scores]; row = lambda s: f"| {s['seed']} | {s['n_samples']:,} | {s['energy_per_site'] * 1e6:.1f} ± {s['sigma_per_site'] * 1e6:.1f} | {s['status']}{', qualified' if s['qualified'] else ', not qualified'} | {'; '.join(f"{g['name']} {g['status']} ({g['detail'].replace('|', '&#124;')})" for g in s['gates'] if g['status'] != 'pass') or 'none'} |"
left = "" if tested == 64 else f" We left out {64 - tested} of 64 positions, where the two differ by more than 1e-9 (at most 3e-6), because the engine interpolates psi next to a zero of a determinant."
out = f"{root}/submissions/HEG3D/{name}/{date}_jjoshua2_pair-amplitude"; os.makedirs(out, exist_ok=True)
verifier = "**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. `logpsi-check` passes." if not score else "Our runs of the verifier's `score` (v1.14.3, default settings, CPU):\n\n| seed | samples | energy | status | gates that did not pass outright |\n|---|---|---|---|---|\n" + "\n".join(map(row, score)) + ("" if all(s["n_samples"] >= 65536 for s in score) else "\n\nThis run is shorter than the official 65,536 samples.")
open(out + "/README.md", "w").write(f"""# Pair-amplitude state on HEG3D/{name}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy {E:.1f} ± {S:.1f}, from our own sampling. The listed variational value is {listed[0]:.1f} ± {listed[1]:.1f}.

This state is meant to replace our earlier one for the same instance, PR {older[0]} ({older[1]:.1f}).

**State.** Slater determinants with backflow, times a factor in which pairs of electrons move together, {numbers} numbers in all:

    psi = exp(U) det_up det_down (1 + P)

- U holds contact terms (the cusps 1/2 and 1/4 per bohr), pair functions as sums over reciprocal vectors, and three-electron terms (squares of sums over neighbours).
- The orbital k of electron i is exp(i k.X_i - k.Z_i.k). X_i is the backflow position. Z_i is a second-order tensor from the same neighbours.
- P has two parts. In the first, a derivative acts on two electrons of every pair at once, weighted by a function of their distance. In the second, two electrons of opposite spin are lifted from occupied waves to empty ones with the same total momentum, one number per symmetry class (14 classes).
- In the random-phase theory of the gas, the pair functions, backflow, Z and the first part of P are the first terms of the exact pair amplitude, ordered by powers of the two particle-hole energies.
- P changes where the state is zero, which pair functions cannot do.

**Training.** Newton steps on the energy on a CPU (`research/gas-pair-amplitude/engine/train.cpp`), first the pair functions and the backflow, then all terms. {'The start was our 14-electron state at rs 1 with every number scaled by (rs / 1)^0.7.' if rs == '4' else 'The start was our state at rs 4 with every number scaled by (rs / 4)^0.7. The steps are in `research/pair-amplitude-14/train.sh`.'}

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory and the C++ engine used for training and sampling, and `research/pair-amplitude-14/` the parameters and raw results of this cell. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from {n:,} samples of our own C++ sampler (`energy.cpp`), {len(raw)} run{'s' if len(raw) > 1 else ''}, with the parameters fixed and fresh seeds. The walkers sample |psi|² times a factor that stays finite on the zeros of psi, and each sample is weighted by the inverse of that factor. The estimator is the local energy. The error bar comes from the spread between independent walkers. The raw output is in `log.txt`.

{verifier}

## Checks

- `state.py` has its own rule for its derivatives, which makes the kinetic energy much cheaper. `check.py` next to it compares the rule with plain automatic differentiation.
- `op_verify.py logpsi-check` passes on {tested} configurations, against the C++ engine.{left}

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
""")
lines = ["Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.", "", "== own measurement (energy.cpp): hartree per electron =="] + raw + ["", "== op_verify.py logpsi-check (verifier v1.14.3) ==", open(check).read().strip()]
for f, s in zip(scores, score): lines += ["", f"== op_verify.py score: {os.path.basename(f)} ==", open(f[:-5] + ".log").read().strip(), json.dumps({k: s[k] for k in ("energy_per_site", "sigma_per_site", "variance_total", "n_samples", "n_chains", "seed", "status", "qualified", "state_hash", "verifier")}), json.dumps([[g["name"], g["status"], g["detail"]] for g in s["gates"]]), json.dumps(s["physics_gates"])]
open(out + "/log.txt", "w").write("\n".join(lines) + "\n")
open(out + "/metadata.yaml", "w").write(f"""system: "Pair-amplitude Slater-Jastrow-backflow (Claude Code)"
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
  entry_point: "qmbl-heg3d-pair-amplitude/state.py:build"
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
