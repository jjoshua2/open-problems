"""entry files for 16x16 with n+n electrons from the result files; mk.py n commit outdir"""
import json, sys, hashlib, subprocess, os
n, commit, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]; D = f"/home/claude/pk/pkg/{n}"; CORE = {120: 8, 118: 20, 116: 8}[n]
S = [json.load(open(f"/home/claude/pk/r/sc_{n}_{s}.json")) for s in (1, 2) if os.path.exists(f"/home/claude/pk/r/sc_{n}_{s}.json")]
C = json.load(open(f"/home/claude/pk/r/comb_{n}.json")) if len(S) == 2 else None
inst = f"Hubbard/square_256_P_{n}_8"; sha = hashlib.sha256(open(D + "/state.npz", "rb").read()).hexdigest()
ref_ = "[#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221)"
SM = lambda c, h, e, u: f"The state was trained on 6x16 with 44+44 electrons (the start of {ref_}), then for 40 steps on 8x16 with {c} electrons, which has the same share of holes as this cell ({h}), to about {e} per site. All local numbers were then carried to 16x16 as they are, with the orbitals rebuilt on the 16x16 mean-field stripe and c0 fitted again. That state, with no training on 16x16, has {u} in our own sampling. Then stochastic reconfiguration of all numbers on 16x16, 14 steps of 6,144 samples. The checkpoint is the average over the last steps."
X = {120: dict(listed="-0.640529 ± 0.000049", lv=-0.640529, ls=0.000049, own="-0.641571 ± 0.000102", on="8,192", rh="1.003", lp="7e-14 for the C++, 2e-13 for the JAX version", train=SM("60+60", "1/16", "-0.6411", "-0.64131 ± 0.00027")),
 118: dict(listed="-0.672148 ± 0.000052", lv=-0.672148, ls=0.000052, own="-0.672381 ± 0.000079", on="12,288", rh="1.001", lp="7e-14", train=f"The state was trained on 6x16 with 44+44 electrons (the start of {ref_}, 1/12 holes) and carried to 16x16 with all local numbers as they are; without training there it has -0.67205 ± 0.00029 in our own sampling. Two runs of stochastic reconfiguration on 16x16 followed, 16 steps of 4,096 samples from this state, and 14 steps of 6,144 samples from a blend with the state of our 120+120 cell (a quarter of its changes). Both ended at the same energy. Their numbers were averaged and trained for 10 more steps of 12,288 samples. The checkpoint is the average over the last steps."),
 116: dict(listed="-0.701353 ± 0.000032", lv=-0.701353, ls=0.000032, own="-0.701551 ± 0.000099", on="8,192", rh="1.001", lp="9e-14", train=SM("58+58", "3/32", "-0.7029", "-0.70131 ± 0.00018"))}[n]
E, sg = (C["energy_per_site"], C["sigma_per_site"]) if C else (S[0]["energy_per_site"], S[0]["sigma_per_site"])
f = lambda e, s: f"{e:.6f} ± {s:.6f}"
rows = "\n".join(f"| `score`, seed {s['seed']} | {s['n_samples']:,} | {f(s['energy_per_site'], s['sigma_per_site'])} | {'qualified' if s['qualified'] else 'NOT QUALIFIED'}, {'all tests pass' if s['status'] == 'pass' else s['status'] + ': ' + ', '.join(g['name'] for g in s['gates'] if g['status'] != 'pass')} |" for s in S)
z = abs(S[0]["energy_per_site"] - S[1]["energy_per_site"]) / (S[0]["sigma_per_site"] ** 2 + S[1]["sigma_per_site"] ** 2) ** .5 if C else 0
two = f"two runs of the official verifier's `score`, run by us with its burn-in sweeps switched on (see Measurement). They agree within {z:.1f} combined standard errors, and the energy is their inverse-variance average" if C else "one run of the official verifier's `score`, run by us with its burn-in sweeps switched on (see Measurement)"
TXT = dict(tails=lambda d: f"a few local energies lie far out ({d.split(' (')[0]}), so its error bar settles more slowly.", modes=lambda d: f"{d}.")
M = X["lv"] - E; CROWD = {118: "After 140 sweeps the chains from all holes together and from one sublattice had the energy and log psi of the random starts; those from spins apart had nearly arrived, and those from one block of pairs were still climbing."}.get(n, "After 140 sweeps the last three had the energy and log psi of the random starts; the chains from one block of pairs were still climbing."); STOP = " The run with seed 1 was stopped once and continued" if n == 120 else ""; W = [(s["seed"], g) for s in S for g in s["gates"] if g["status"] != "pass"]; WARN = "".join(f"The run with seed {q} has a warning, {g['name']}: {TXT[g['name']](g['detail'])} " for q, g in W) + ("All other tests pass.\n\n" if W else ""); JT = {120: ("2.1e-12", "3.7e-11"), 118: ("1.1e-11", "1.8e-11")}[n]; MARGIN = f"This state is {M:.5f} lower, {M / (sg ** 2 + X['ls'] ** 2) ** .5:.1f} combined standard errors."
md = f"""# Propagator backflow with a two-body response on {inst}

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy **{f(E, sg)}** per site, from {two}. QMBL has not measured this state yet.
The listed variational value is {X['listed']} (variational auxiliary-field Monte Carlo, VarBench dataset). {MARGIN} We know of no other entry on this cell.

**State.** {n} up and {n} down electrons on the periodic 16x16 cell, U = 8: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)]. It is the form of our 6x48 entries [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) and [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222).

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,275 trained numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 trained numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used, and no published parameters for psi0 either: its orbitals start from a mean-field stripe with two hand-set constants, and its tables from a plain hopping kernel and a constant field.

**Training.** On a CPU, mostly on smaller cells. {X['train']}

**Code.** `research/hubbard-16x16-few-holes/entry/16x16_{n}/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier. On a machine with a GPU it runs `jax_host.py`, otherwise `fast_host.cpp` (compiled on first use, needs g++ and NumPy), both in double precision. The training code is two folders up. Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | status |
|---|---|---|---|
{rows}
| own sampler, 128 chains from random configurations | {X['on']} | {X['own']} | split R-hat {X['rh']} |

{WARN}The verifier was v1.14.3 with three changes of ours, none of which touches how energies or error bars are computed:

- its 256 burn-in sweeps are switched on, the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips them on lattice models;
- it saves after every block and can continue after a stop{'.' + STOP if STOP else ''};
- it doesn't round configurations that are integers already, only to save time.

The runs above used the C++ on a CPU.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference {X['lp']}, output in `log.txt`).
- The JAX version gives the same log psi as the C++ on 1,202 connected configurations (largest difference {JT[0]}) and along chains ({JT[1]}). Inside the verifier, with 8 chains and the same seed, both give the same chains and the same local energies to 1e-13 relative. **We had no GPU, so all of this ran on a CPU.**
- The verifier's two local-energy evaluations agree on this state to 7e-12.
- Crowded starts: 16 chains each from all pairs in one block, all holes together, up and down spins apart, and all pairs on one sublattice, every one after 40 random hops, because the exact arrangements make the determinant singular. All begin at far lower weight. {CROWD} No region with more weight was found.
- Not run: `ed-gate`, and a timing on a GPU.

## Running it

It needs NumPy and g++, and nothing beyond the verifier's own JAX for the GPU. Where JAX sees a GPU, the state first compares four configurations with the C++ and goes back to the CPU if they differ or the GPU fails.
We expect one measurement to take about 1 to 2.5 hours on an A100. That is an estimate from operation counts, not a timing. It takes about 3 GB of GPU memory next to the verifier's own; if both don't fit, set `XLA_PYTHON_CLIENT_MEM_FRACTION` below 0.75 for the verifier.
On 4 CPU cores one takes about 2 to 3 hours when nothing else runs. On 16 GB pass `--chunk-size 49152`.

## AI involvement

Claude in Claude Code chose the form, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
"""
meta = f"""system: "Propagator backflow with two-body response (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
harness: "Claude Code"
instance: "{inst}"
energy_per_site: {E:.6f}
sigma_per_site: {sg:.6f}
sigma_method: "chains"
samples: {sum(s['n_samples'] for s in S)}
state:
  framework: "python"
  entry_point: "research/hubbard-16x16-few-holes/entry/16x16_{n}/host_state.py:build"
  build: null
  kernel: null
  adapter: null
  code_url: "https://github.com/jjoshua2/open-problems/tree/{commit}"
  checkpoint_url: "https://github.com/jjoshua2/open-problems/raw/{commit}/research/hubbard-16x16-few-holes/entry/16x16_{n}/state.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {CORE}
  notes: "Rough estimate of training on the three cells and our own measurements. Discarded runs are not counted."
paper: null
date: "2026-12-29"
"""
CORE_ = CORE + round(4 * sum(s["wall_s"] for s in S) / 3600); meta = meta.replace("cpu_core_hours: %d" % CORE, "cpu_core_hours: %d" % CORE_)
os.makedirs(out, exist_ok=True); open(out + "/README.md", "w").write(md); open(out + "/metadata.yaml", "w").write(meta); print(sum(s["wall_s"] for s in S) / 3600, "h", [k for k in ("4 to 6.6", "{CORE}") if k in md + meta])
L = ["Lines of the verifier runs by us; warnings of NetKet and the traceback of our own stop (\"exit 143\") are left out.", ""]
for q in range(1, len(S) + 1): L += [l.rstrip() for l in open(f"/home/claude/pk/r/sc_{n}_{q}.log") if l.startswith(("[score]", "[burn-in", "[continued", "exit"))] + [""]
if C: L += ["op_verify.py combine", json.dumps({k: C[k] for k in ("energy_per_site", "sigma_per_site", "verified", "claim_ready", "new_record", "warnings") if k in C}), ""]
for q, t in (("", "C++"), ("_jax", "JAX on a CPU")): L += [f"op_verify.py logpsi-check, {t}", open(f"/home/claude/pk/r/lpcheck{q}_{n}.txt").read().strip(), ""]
open(out + "/log.txt", "w").write("\n".join(L))
