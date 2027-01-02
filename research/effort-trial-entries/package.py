"""package.py CARDS_DIR OUT_DIR COMMIT TAG [CORE_HOURS]: write one QMBL entry folder from the two verifier cards of a state.
CARDS_DIR holds the unzipped artifacts of the workflow (TAG-first/, TAG-second/ with card.json, log.txt, logpsi.txt). COMMIT is the commit of this branch that holds the state."""
import hashlib, json, os, sys
cards, out, commit, tag = sys.argv[1:5]; HERE = os.path.dirname(os.path.abspath(__file__))
U = 'https://github.com/jjoshua2/open-problems'; P = 'research/effort-trial-entries'
H = 'hartree per electron'; S = 'per site, in units of t'
STEP = 'one step with the Hamiltonian, psi (1 + a (E_loc - E0)), so every amplitude contains a full local energy'
T8 = """The open square can hold its stripe in two directions. The state is a sum of two trained states: one with moments in the plane (2 images, the stripe along x and along y) and one with moments that lean out of the plane (4 images). Together the total spin is about zero (sampled S^2 = 0.06(3)). Each image is one determinant with conditioned backflow: field, spin mixing and hopping depend on the states of the site and its neighbours. It is multiplied by a two-body response, a sum over the bonds of minors of the determinant's Green function."""
T6 = """One determinant over both spins with propagator backflow and two walls (stripes) across the strip, with pair factors that know the open edges, times a two-body response: a sum over pairs of sites of contracted density and spin products inside the determinant."""
C = {
 'hubbard-8x8-step': ('Hubbard/square_64_O_28_8', 'hubbard-8x8-open', 'state.npz', 'python', 'state.py', 'Two stripe orders, two-body response and one Hamiltonian step (Claude Code)', 'two-orders-step', T8 + '\n\nThe sum is then sharpened by ' + STEP + '. The local energy in this factor is bounded.', '-0.69952', S, 52),
 'hubbard-8x8-plain': ('Hubbard/square_64_O_28_8', 'hubbard-8x8-open', 'state_without_step.npz', 'python', 'state.py', 'Two stripe orders with two-body response (Claude Code)', 'two-orders', T8, '-0.69952', S, 52),
 'hubbard-6x16-step': ('Hubbard/rectangular-6x16_96_O_42_8', 'hubbard-6x16-open', 'state.npz', 'python', 'host_state.py', 'Striped backflow, two-body response and one Hamiltonian step (Claude Code)', 'response-step', T6 + '\n\nThe state is then sharpened by ' + STEP + '.', '-0.70307', S, 46),
 'hubbard-6x16-plain': ('Hubbard/rectangular-6x16_96_O_42_8', 'hubbard-6x16-open', 'state_plain.npz', 'python', 'host_state.py', 'Striped backflow with two-body response (Claude Code)', 'response', T6, '-0.70307', S, 46),
 'gas-a': ('HEG3D/rect-3x3x2_36_P_18_18_5', 'gas-36-rs5-a', 'params.npz', 'jax', 'state.py', 'Four rounds of backflow with pair lifts (Claude Code)', 'rounds-lifts', 'Pair function and backflow in four message-passing rounds that also see the density and spin waves, on a sum of eight determinant pairs (one hole in the open shell), with lifts of opposite-spin pairs out of the Fermi sea. Trained with Newton steps.', '-0.0756266', H, 13),
 'gas-b': ('HEG3D/rect-3x3x2_36_P_18_18_5', 'gas-36-rs5-b', 'params.npz', 'jax', 'state.py', 'Three rounds of backflow with a hole pair and pair lifts (Claude Code)', 'rounds-hole-pair', 'Pair function and backflow in three message-passing rounds with long-range terms, a d-wave pair of holes in the open shell, and lifts of opposite-spin pairs out of the Fermi sea. Trained with Newton steps.', '-0.0756266', H, 20),
 'gas-c': ('HEG3D/rect-3x3x2_36_P_18_18_5', 'gas-36-rs5-c', 'params.npz', 'jax', 'state.py', 'Tensor backflow, three-electron terms and pair lifts (Claude Code)', 'tensor-lifts', 'Singlet reference for the open shell, vector and tensor backflow that depends on the other neighbours, three-electron terms, correlated motion of unlike pairs and lifts of pairs. 1,649 numbers, started from random-phase theory and trained with curvature-scaled steps.', '-0.0756266', H, 12),
}
inst, d, par, fw, code, system, slug, text, listed, unit, hours = C[tag]
if len(sys.argv) > 5: hours = sys.argv[5]
r = []
for k in ('first', 'second'):
    f = f'{cards}/{tag}-{k}'
    if os.path.exists(f + '/card.json'): r.append((k, json.load(open(f + '/card.json')), open(f + '/log.txt').read(), open(f + '/logpsi.txt').read() if os.path.exists(f + '/logpsi.txt') else ''))
assert r, 'no card'
assert all(c['qualified'] for _, c, _, _ in r), 'a run did not qualify: ' + str([(k, c['status'], c['qualified']) for k, c, _, _ in r])
w = [c['sigma_per_site'] ** -2 for _, c, _, _ in r]; e = sum(a * c['energy_per_site'] for a, (_, c, _, _) in zip(w, r)) / sum(w); s = sum(w) ** -.5
n = sum(c['n_samples'] for _, c, _, _ in r)
assert e + 3 * s < float(listed), f'not below the listed value: {e} {s}'
date = os.environ.get('DATE', '2026-12-31'); o = f'{out}/submissions/{inst}/{date}_jjoshua2_{slug}'; os.makedirs(o, exist_ok=True)
sha = hashlib.sha256(open(f'{HERE}/{d}/{par}', 'rb').read()).hexdigest()
open(o + '/metadata.yaml', 'w').write(f'''system: "{system}"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude Opus 5.6"
harness: "Claude Code"
instance: "{inst}"
energy_per_site: {e:.8f}
sigma_per_site: {s:.8f}
sigma_method: "chains"
samples: {n}
state:
  framework: "{fw}"
  entry_point: "{P}/{d}/{code}:build"
  build: null
  kernel: null
  adapter: null
  code_url: "{U}/tree/{commit}"
  checkpoint_url: "{U}/raw/{commit}/{P}/{d}/{par}"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "4-core CPU virtual machines, no GPU"
  gpu_hours: 0
  cpu_core_hours: {hours}
  notes: "Rough estimate of training. Verifier runs are not counted."
paper: null
date: "{date}"
''')
gate = lambda c: ', '.join(f"{g['name']} {g['status']}" + (f" ({g['detail']})" if g.get('detail') else '') for g in c['gates'] if g['status'] != 'pass') or 'none'
rows = '\n'.join(f"| {k} sampler | {c['seed']} | {c['n_samples']:,} | {c['energy_per_site']:.7f} ± {c['sigma_per_site']:.7f} | {c['status']}, qualified | {gate(c)} |" for k, c, _, _ in r)
missing = '' if len(r) == 2 else '\n\nOnly the ' + r[0][0] + ' sampler was run.'
ck = 'passes on the configurations in `configs.npz` (output in `log.txt`)' if any('"pass": true' in l for *_, l in r) else 'was not run for this parameter file. The same code passes with the other parameter file of the folder'
open(o + '/README.md', 'w').write(f'''# {system.replace(' (Claude Code)', '')} on {inst}

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies are {unit}, errors one standard error.

Energy {e:.7f} ± {s:.7f}. The best listed value is {listed}.

**State.** {text}

**Code.** `{P}/{d}/` at the commit in `metadata.yaml`: `{code}` is the log psi for the verifier, `{par}` the checkpoint. Code and checkpoint are Apache-2.0.{" It needs numpy and g++; the C++ file is compiled on first use." if fw == 'python' else ''}

## Measurement

`energy_per_site` is the weighted mean of our runs of the verifier's `score` (v1.14.4, unchanged, on CPU, with `QMBL_ISOLATE=0`, on 4-core machines that limit a run to 6 hours, so the budget of samples was reduced beforehand where needed). No sample was clipped or left out.

| run | seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|---|
{rows}{missing}

`op_verify.py logpsi-check` {ck}.

## AI involvement

Claude Opus 5.6 in Claude Code chose the state, wrote the code, trained and measured it, in a timed test of the model on this cell. The account owner set the goal.
''')
open(o + '/log.txt', 'w').write('\n\n'.join(f'$ op_verify.py score, {k} sampler, seed {c["seed"]}\n{l}\n$ op_verify.py logpsi-check\n{x}' for k, c, l, x in r))
print(o, f'{e:.7f} +- {s:.7f}', n)
