"""python finish.py cell files run-url worktree [score_1.json score_2.json]     writes the submission folder of a cell into a checkout of the leaderboard's repository (upstream main, new branch)
cell: s96 s96all s96fit ss16 v192 s216 s384 v256 v432;  files: quoted glob of the sample files of one state, such as "in/*/384_s384_*.npz";  the state must be in entry/<name>/ (sum2/make_entry.py), committed and pushed first"""
import glob, hashlib, json, os, subprocess, sys, numpy as np
h = os.path.dirname(os.path.abspath(__file__)); cell, files, run, wt = sys.argv[1:5]; cards = [json.load(open(p)) for p in sys.argv[5:7]]
CELLS = {"s96": ("shuriken_96", 96, "-0.43826(1)"), "s96all": ("shuriken_96_all", 96, "-0.43826(1)"), "s96fit": ("shuriken_96_fit", 96, "-0.43826(1)"), "ss16": ("ss-16x16-0.7_256", 256, "-0.37642"), "v192": ("pyrochlore-2x4x6_192", 192, "-0.4915(2)"), "s216": ("shuriken_216", 216, "-0.4376(1)"), "s384": ("shuriken_384", 384, "-0.4371(1)"), "v256": ("pyrochlore-4x4x4_256", 256, "-0.485584(3)"), "v256asis": ("pyrochlore-4x4x4_256_asis", 256, "-0.485584(3)"), "v256fitted": ("pyrochlore-4x4x4_256_fitted", 256, "-0.485584(3)"), "v432fitted": ("pyrochlore-3x3x3_432_fitted", 432, "-0.48851(3)"), "s96allfitted": ("shuriken_96_fitted", 96, "-0.43826(1)"), "v192fitted": ("pyrochlore-2x4x6_192_fitted", 192, "-0.4915(2)"), "s216fitted": ("shuriken_216_fitted", 216, "-0.4376(1)"), "v256b": ("pyrochlore-4x4x4_256", 256, "-0.485584(3)"), "ss12": ("ss-12x12-0.7_144", 144, "-0.38359354(182)"), "v432": ("pyrochlore-3x3x3_432", 432, "-0.48851(3)")}
name, N, listed = CELLS[cell]; family, inst = ("ShastrySutherland", "square_256_P_J0.7_Jd1") if cell == "ss16" else ("ShastrySutherland", "square_144_P_J0.7_Jd1") if cell == "ss12" else ("Heisenberg", name.removesuffix("_all").removesuffix("_fit").removesuffix("_asis").removesuffix("_fitted") + "_P"); E = f"{h}/entry/{name}"; p = np.load(E + "/state.npz"); g = {k: float(p[k]) for k in "tmqswk"}; K = len(p["G"]); sh = lambda c: subprocess.run(c, shell=True, capture_output=True, text=True, cwd=h, check=True).stdout.strip(); commit = sh("git log -1 --format=%H -- entry sum2"); day = sh("date -u +%F")
F = sorted(glob.glob(files)); assert F, files; A = [(lambda e: e[:, e.shape[1] // 4:])(np.load(f)["o"][..., 4] / N) for f in F]; M = np.concatenate([a.mean(1) for a in A]); st = np.concatenate([np.arange(32) < 16] * len(A)); se = lambda y: y.std(ddof=1) / len(y)**.5; n = min(a.shape[1] for a in A); B = np.concatenate([a[:, -n:] for a in A]); e = np.concatenate([a.ravel() for a in A]); m = e.mean(); scatter = se(M); block = max(se(B[:, :n // b * b].reshape(len(B), -1, b).mean(2).ravel()) for b in (1, 3, 10, 30, 100, 300) if n // b > 3); s = max(scatter, block)
d2 = np.sort(abs(e - np.median(e)))[::-1]; hill = lambda k: k / np.log(d2[:k] / d2[k]).sum(); t1, t2, share = hill(max(5, e.size // 100)), hill(max(5, e.size // 1000)), d2[0]**2 / (d2**2).sum(); fc = json.load(open(f"{h}/states/{cell}.json")); own = (m, s, e.size); ver = ""
if len(cards) == 2:
    assert all(c["qualified"] for c in cards), "a verifier run is not qualified"; q = [(c["energy_per_site"], c["sigma_per_site"]) for c in cards]; w = [1 / b**2 for _, b in q]; m = (q[0][0] * w[0] + q[1][0] * w[1]) / sum(w); s = sum(w)**-.5; size = 131072; warn = lambda c: "; ".join(f"{x['name']} ({x['detail']})" for x in c["gates"] if x["status"] != "pass") or "none"
    ver = f"""The unmodified verifier (v1.14.4), both samplers at full budget, [on GitHub's machines]({run}). It sampled the C++ version of the state (`sum2/sum.cpp`).

| Run | Energy per site | Status |
|---|---:|---|
""" + "".join(f"| seed {k+1}, {'first' if k == 0 else 'second'} sampler | {a:.6f} ± {b:.6f} | {c['status']}, qualified: {c['qualified']} |\n" for k, ((a, b), c) in enumerate(zip(q, cards))) + f"| **combined** | **{m:.6f} ± {s:.6f}** | the runs differ by {abs(q[0][0] - q[1][0]) / np.hypot(q[0][1], q[1][1]):.1f} sigma |\n\n" + "".join(f"- Gates of seed {k+1} that did not pass cleanly: {warn(c)}.\n" for k, c in enumerate(cards)) + "- The verifier runs 16 of its 4,096 burn-in sweeps on lattices ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), so our own sampling below is the check on warm-up.\n\n### Our own sampling\n\n"
elif cards:      # second sampler only: a check beside our own sampling, which gives the energy
    c = cards[0]; size = e.size; a, b = c["energy_per_site"], c["sigma_per_site"]; ver = f"**Official verifier:** the unmodified v1.14.4 with its second sampler at full budget gives {a:.6f} ± {b:.6f} ({c['status']}, qualified: {c['qualified']}), {abs(a - m) / np.hypot(b, s):.1f} sigma from our own sampling. Gates that did not pass cleanly: {'; '.join(x['name'] + ' (' + x['detail'] + ')' for x in c['gates'] if x['status'] != 'pass') or 'none'}. The first sampler was not run: it needs too long for the free machines we used.\n\n"
else: size = e.size
d = f"{wt}/submissions/{family}/{inst}/{day}_jjoshua2_sum-of-copies-second-order"; os.makedirs(d, exist_ok=True); base = "https://github.com/jjoshua2/open-problems"; path = f"{commit}/research/lattice-energy-factor/sum"
open(d + "/metadata.yaml", "w").write(f'''system: "Sum of {K} copies of a projected pair state with second-order local-energy factor (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude Opus 5.6"
harness: "Claude Code"
instance: "{family}/{inst}"
energy_per_site: {m:.8f}
sigma_per_site: {s:.7f}
sigma_method: "{'chains' if len(cards) == 2 or scatter >= block else 'blocking'}"
samples: {size}
state:
  framework: "jax"
  entry_point: "state.py:build"
  build: null
  kernel: null
  code_url: "{base}/tree/{path}/sum2"
  checkpoint_url: "{base}/raw/{path}/entry/{name}/state.npz"
  checkpoint_sha256: "{hashlib.sha256(open(E + '/state.npz', 'rb').read()).hexdigest()}"
  licence: "Apache-2.0"
compute:
  hardware: "GitHub-hosted runners, 4 vCPU each"
  gpu_hours: 0
  cpu_core_hours: null
  notes: "Core-hours were not logged."
paper: null
date: "{day}"
''')
open(d + "/README.md", "w").write(f'''# Sum of {K} copies of a pair state with a second-order local-energy factor on {inst}

Prepared by an AI system (Claude), not checked by a person.

**Energy: {m:.6f} ± {s:.6f} per site (S.S units)**, from {"two full runs of the verifier on GitHub's machines" if len(cards) == 2 else "our own sampling"}. The listed variational value is {listed}.{"" if cards else " **No run of the official verifier was made on this state.**"}

## The state

    phi(x) = det f(up sites, down sites)      one spin per site, total S^z = 0, {"f not symmetric" if cell in ("ss16", "ss12") else "f symmetric"}, with the sign (-1)^(sum of the up sites)
    Psi(x) = sum_g phi(x g)                   g: {K} symmetries of the lattice, the identity among them
    state  = Psi exp(a G) (1 + (1 - a) (G + s' u^2)),    G = -t u + s' (W - w),    s' = s / (1 + (R / 100000 q)^2)
    u = E - m,    E = (H Psi)(x) / Psi(x),    W = (H^2 Psi)(x) / Psi(x) - E^2,    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2)

{"The fitted pair state is a crystal with a pattern of strong bonds. The lattice's 128 symmetries turn it into 32 different states: four near copies, and 28 with the pattern elsewhere, which overlap by 0.02 or less each. Adding all of them restores every symmetry and needs no new parameters." if cell in ("s96all", "s96fit", "s96allfitted") else "The fitted pair state breaks a few of the lattice's symmetries by a little. `copies.py` finds the symmetries that turn it into a close but different state. Adding up those copies restores the symmetries and needs no new parameters."} The factor is a short step of imaginary time to second order, built from the sum's own local energy E and the next term W. `R` measures how close the configuration is to a zero (formula in `sum2/state.py`). Summing copies is standard symmetry projection. We found no earlier use of the factor as a state, after a short search.

- **Parameters:** f, plus six: t = {g["t"]:.4f}, s = {g["s"]:.4f}, m = {g["m"]:.4f}, q = {g["q"]:.4f}, w = {g["w"]:.4f} and k = {g["k"]:.4f} (total S.S units).
- **Training:** f was fitted on CPU as a single state, by stochastic reconfiguration{", and then again for the energy of the sum without the factor" if "fit" in cell else ""}. t was tuned afterwards on samples of the sum, with s = 0.188 t^2.
- **Provenance:** {"f was fitted by another agent of the same account (branch `hubbard-x-shastry-sutherland-cpu-route-20261225`, file `research/x-shastry-cpu/runs/ss12_07_second_s1.npz`), with the training code of our 16x16 entry" if cell == "ss12" else "our own fits in the same project. This replaces a single copy of the same f in an earlier entry of ours"}.
- **Forecast:** {fc["forecast"]:.6f} ± {fc["se"]:.6f}, from reweighted samples, written down before the sampling below.

## Measurement

{ver}{len(F)} independent run{"s" if len(F) > 1 else ""} of `sum2/long_sum.py`{"" if len(cards) == 2 else f" [on GitHub's machines]({run})"}, 32 chains each, half from stored configurations and half from random ones. After 360 sweeps of burn-in the first quarter of each run is left out as well. No other samples are removed.

| | Energy per site |
|---|---:|
''' + "".join(f"| {os.path.basename(f)[:-4]} | {a.mean():.6f} |\n" for f, a in zip(F, A)) + f'''| chains from stored configurations | {M[st].mean():.6f} ± {se(M[st]):.6f} |
| chains from random configurations | {M[~st].mean():.6f} ± {se(M[~st]):.6f} |
| **all, {own[2]:,} samples** | **{own[0]:.6f} ± {own[1]:.6f}** |

- **Error bar:** the larger of the scatter of the chain means ({scatter:.6f}) and of blocks of up to 300 samples ({block:.6f}).
- **Tails:** the tail index is {t1:.1f} from the largest 1% of deviations and {t2:.1f} from the largest 0.1%{", so the error bar is less certain than its size suggests" if min(t1, t2) < 2.5 else ""}. The largest single sample carries {100 * share:.1f}% of the variance.
- The submitted JAX version agrees with the C++ code that was sampled, and passes the verifier's `logpsi-check`. The JAX version has not been scored itself.

## AI involvement

Claude (Anthropic) worked out the form in several sessions of one project, wrote the code, and trained and measured the state. The account owner set the goals.
''')
check = f"{h}/entry/{name}/check.txt"; log = "".join(f"$ op_verify.py score, seed {c.get('seed', k + 1)}\n" + json.dumps({q: c.get(q) for q in ("energy_per_site", "sigma_per_site", "status", "qualified", "gates", "repeat_check", "variant")}, indent=1) + "\n\n" for k, c in enumerate(cards)) + f"Own sampling, {run if not cards else 'long_sum.py'}\nLast line of each run, before the cut.\n\n"
for f in F: log += os.path.basename(f) + " " + (open(f[:-4] + ".log").read().strip().splitlines()[-1] if os.path.exists(f[:-4] + ".log") else "") + "\n"
open(d + "/log.txt", "w").write(log + "\n$ op_verify.py logpsi-check --state jax:state.py:build --params state.npz\n" + open(check).read()); print(d, f"{m:.6f} {s:.6f} stored-random z {(M[st].mean() - M[~st].mean()) / np.hypot(se(M[st]), se(M[~st])):.1f}, tails {t1:.2f} {t2:.2f}")
