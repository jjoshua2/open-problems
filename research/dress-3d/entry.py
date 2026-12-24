"""Write the leaderboard entry folder of one 14-electron cell (rs), or of 54 electrons (54_rs), from the files in data/ and the verifier's score files.
python entry.py rs commit out_root core_hours "energy json files" logpsi-check.txt "score json files, or empty" """
import hashlib, json, os, sys, numpy as np
rs, commit, root, hours, own, check, scores = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5].split(), sys.argv[6], sys.argv[7].split()
here = os.path.dirname(os.path.abspath(__file__)); cell = "14_" + rs if "_" not in rs else rs; N, rs = cell.split("_"); name = f"sc_{N}_P_{int(N) // 2}_{int(N) // 2}_{rs}"; base = ("pair" if N == "14" else "three") + cell; rel = f"qmbl-heg3d-energy-factor/weights/{name}/params.npz"; fork = "https://github.com/jjoshua2/open-problems"; date = os.environ.get("DATE", "2026-12-23")
listed = {"3": (-73388.96, 13.9), "4": (-82065.12, 10.2), "6": (-74066.86, 7.1), "7": (-68578.33, 5.8), "8": (-63483.05, 4.6), "9": (-58937.01, 3.5), "54_15": (-40175.02, 1.2), "54_7.5": (-65324.62, 2.4), "54_4": (-82132.78, 4.5), "54_3": (-74800.38, 7.5)}[cell if N != "14" else rs]
runs = [json.load(open(f)) for f in own]; w = np.array([r["samples"] for r in runs], float); e = np.array([r["energy"] for r in runs]); E = (w * e[:, 0]).sum() / w.sum(); S = np.sqrt(((w * e[:, 1])**2).sum()) / w.sum(); n = int(w.sum())
fc = json.load(open(f"{here}/data/{base}_forecast.json")); dr = json.load(open(f"{here}/data/{base}_direct31.json")); W = np.load(f"{here}/../../{rel}"); numbers = sum(np.size(W[k]) for k in W.files if k not in ("vc", "v0"))
score = [json.load(open(f)) for f in scores]; row = lambda s: f"| {s['seed']} | {s['n_samples']:,} | {s['energy_per_site'] * 1e6:.1f} ± {s['sigma_per_site'] * 1e6:.1f} | {s['status']}{', qualified' if s['qualified'] else ', not qualified'} | {'; '.join(f"{g['name']} {g['status']} ({g['detail'].replace('|', '&#124;')})" for g in s['gates'] if g['status'] != 'pass') or 'none'} |"
out = f"{root}/submissions/HEG3D/{name}/{date}_jjoshua2_energy-factor"; os.makedirs(out, exist_ok=True)
verifier = "**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. `logpsi-check` passes." if not score else "Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`, " + ("because the default isolated mode takes the derivatives another way and did not finish 4,096 samples in 8 minutes on our CPU" if N == "14" else "because the default isolated mode takes the derivatives another way, at about 3 seconds and 50 MB per sample on our CPU. To fit in 15 GB, the gates evaluated log psi in batches of 64 instead of 4,096, which gives the same numbers") + "):\n\n| seed | samples | energy | status | gates that did not pass outright |\n|---|---|---|---|---|\n" + "\n".join(map(row, score)) + ("" if all(s["n_samples"] >= 65536 for s in score) else "\n\nThis run is shorter than the official 65,536 samples.")
open(out + "/README.md", "w").write(f"""# Local-energy factor on HEG3D/{name}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy {E:.1f} ± {S:.1f}, from our own sampling. The listed variational value is {listed[0]:.1f} ± {listed[1]:.1f}.

**State.** A Slater-Jastrow-backflow state times a bounded factor built from the state's own local energy, {numbers} numbers in all:

    psi'(x) = exp(U(x)) det M(y) * exp(-T A(x)),   A = w tanh(q / w),   q = (E_L(x) - m) / (1 + |grad log psi|^2 / c)

- E_L is the local energy of an inner state with the same zeros, written out in closed form. Its electron-electron contacts are softened over 0.2 rs, in the cusp term and the Coulomb term together. A is smooth and bounded, and it vanishes at the zeros of the state.
- m, w and c are the median, four robust standard deviations and twice the median squared gradient, read off samples of the inner state. T was set the same way, by the energy it predicts on those samples. None of them was trained.
- U holds pair functions (periodic, with the cusps 1/2 and 1/4 per bohr), charge and spin density shells, and capped three-electron terms (vector and quadrupole sums over neighbours).
- M is a pairing matrix: the occupied plane waves plus three empty shells with one weight each, at backflow coordinates y.

**The factor.** Its gain was forecast from the inner state alone, and the forecast was committed before the new state was sampled: {fc['forecast'][0]:.1f} ± {fc['forecast'][1]:.1f} forecast, {dr['gain'][0]:.1f} ± {dr['gain'][1]:.1f} sampled.
The rest of the improvement over the listed value comes from the smooth periodic pair functions, the three-electron terms, the pairing weights and the refit.

**Training.** Damped Newton steps on the energy (`opt3.py`) on a CPU, then {'six' if N == '14' else 'two'} more on the pair and three-electron terms with the factor held fixed. The starting weights were fitted to the Slater-Jastrow-backflow state of [patunz's entry](https://github.com/quantum-many-body-leaderboard/open-problems/tree/main/submissions/HEG3D/{name}/2026-12-09_patunz_sjb) (Apache-2.0).{'' if N == '14' else ' The three-electron terms started from those of our ' + ('14-electron state at rs 9.' if rs == '15' else '54-electron state at rs 15.')}

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-energy-factor/state.py` is the log psi for the verifier (JAX, double precision), `research/dress-3d/` holds the C++ engine used for training and sampling, the refits, the forecast and the raw results. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from {n:,} samples of our own C++ sampler (`compare.py`), {len(runs)} run{'s' if len(runs) > 1 else ''}, with the parameters fixed and fresh seeds. The error bar comes from the spread of the chain means. The estimator is the local energy of the state without the factor plus a gradient term, K T^2 |grad A|^2, averaged over samples of the full state. It has the same mean as the local energy of the full state.
On the state before its last refit, the two estimators differ by {dr['local_minus_gradient_form'][0]:.0f} ± {dr['local_minus_gradient_form'][1]:.0f}. The raw output is in `log.txt`.

{verifier}

## Checks

- `op_verify.py logpsi-check` passes on 64 configurations, against the C++ engine.
- The engine's gradients and Laplacian match finite differences of the JAX reference state.
- The largest local energies come from configurations close to a zero of the state, where the slope of the factor is multiplied by 1/distance (`tails.py`, checked at rs 9). In theory the tail index is 3 there, as for any state with zeros, so the variance is finite. A short run can still see an index near 2 or below. The estimator behind `energy_per_site` has lighter tails (3.4 to 4.0 in 15,360 samples, against 1.8 to 2.6).

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
""")
lines = ["Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.", "", "== own measurement (compare.py): microhartree per electron; energy is [mean, standard error] =="] + [json.dumps(r) for r in runs] + ["", "== gain of the factor (dress3.py): forecast from the inner state, then the direct run ==", json.dumps({k: fc[k] for k in ("electrons", "rs", "D", "T", "forecast", "parent", "samples")}), json.dumps(dr), "", "== op_verify.py logpsi-check (verifier v1.14.3) ==", open(check).read().strip()]
for f, s in zip(scores, score): lines += ["", f"== op_verify.py score: {os.path.basename(f)} ==", open(f[:-5] + ".log").read().strip(), json.dumps({k: s[k] for k in ("energy_per_site", "sigma_per_site", "variance_total", "n_samples", "n_chains", "seed", "status", "qualified", "state_hash", "verifier")}), json.dumps([[g["name"], g["status"], g["detail"]] for g in s["gates"]]), json.dumps(s["physics_gates"])]
open(out + "/log.txt", "w").write("\n".join(lines) + "\n")
open(out + "/metadata.yaml", "w").write(f"""system: "Local-energy factor on Slater-Jastrow-backflow (Claude Code)"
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
  entry_point: "qmbl-heg3d-energy-factor/state.py:build"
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
