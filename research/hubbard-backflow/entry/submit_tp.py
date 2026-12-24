"""Entry folders for the U = 12 cells with t': submit_tp.py results.json out_dir code_commit artifact_commit.
results.json: {instance_id: {tag, period, filling, energy, sigma, samples, method, measured, log, sha256, folder, note}} (collect.py writes it)."""
import json, os, sys
R = json.load(open(sys.argv[1])); out, code, art = sys.argv[2:5]; CODE = "https://github.com/jjoshua2/open-problems"; ART = "https://github.com/jjoshua2/qmbl-artifacts"; DATE = R.pop("date"); hours = R.pop("hours")
README = """# Conditioned propagator backflow on {iid}

Prepared by an AI system (Claude in Claude Code), not checked by a person.

**Energy {energy:.6f} ± {sigma:.6f} per site**, {measured}. The listed value is {listed} (Marino, Becca and Tocchio 2022, {listed_state} state with Jastrow and backflow), so this is {gain:.4f} per site lower.

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the {nel} occupied orbitals of a bond-centred stripe with its moments in the plane.
Here the charge period is {period} and the spin period is {spin}, with {filling} electrons at the momenta 0, 1, 2 and 3 (in units of 2 pi / 6) across the ladder, where a translation also flips the in-plane moment. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The next-neighbour hopping enters the Hamiltonian, the starting orbitals and the trained parameters; the gates have no diagonal term of their own.
The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). It is the same ansatz as our entries on 6x32, 6x48 and 6x64 at U = 8 (pull requests 178 to 180). {start}

**Training.** Stochastic reconfiguration with the MARCH update on a CPU, first on 6x16, 6x20 or 6x24, then on this cell with about 2,000 samples per step. The tables were passed on from one t' to the next.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/wide/cbf_host_state.py` is the log psi for the verifier (double precision, compiled with g++ on first use; needs only numpy). `cbf.cpp` and `cbf.py` are the engine for training and sampling, `ttrain.py` the trainer, `restripe.py` the change of stripe and filling, `tmeasure.py` the measurement.
Code and checkpoint are Apache-2.0.

**Running the verifier.** It is a CPU host state, so a GPU doesn't help it. {timing} If you set `--chunk-size`, please use 8192 or more: a configuration has about {conn} connected ones with t', and smaller chunks split them into tiny calls. NetKet 3.22.4 skips the burn-in that `score` asks for (verifier pull request 4), so without that fix the chains' warm-up ends up in the samples.

## Measurement

{method}

## Checks

{checks}

## AI involvement

Claude in Claude Code added t' to the code, chose the stripes and fillings, trained the states and measured them. The account owner set the goal and the general direction.
"""
META = '''system: "Conditioned propagator backflow (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "FILL IN"
harness: "Claude Code"
instance: "{iid}"
energy_per_site: {energy:.6f}
sigma_per_site: {sigma:.6f}
sigma_method: "{sigma_method}"
samples: {samples}
state:
  framework: "python"
  entry_point: "research/hubbard-backflow/entry/wide/cbf_host_state.py:build"
  build: null
  kernel: null
  code_url: "{CODE}/tree/{code}"
  checkpoint_url: "{ART}/raw/{art}/{folder}/state.npz"
  checkpoint_sha256: "{sha256}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core Intel Xeon 2.1 GHz virtual machine, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hours}
  notes: "{hours_note}"
paper: null
date: "{DATE}"
'''
for iid, r in R.items():
    d = f"{out}/{iid}/{DATE}_jjoshua2_conditioned-propagator-backflow"; os.makedirs(d, exist_ok=True); v = dict(r, iid=iid, CODE=CODE, ART=ART, code=code, art=art, DATE=DATE, hours=hours[0], hours_note=hours[1])
    open(f"{d}/README.md", "w").write(README.format(**v)); open(f"{d}/metadata.yaml", "w").write(META.format(**v)); open(f"{d}/log.txt", "w").write(r["log"])
print(len(R), "entries")
