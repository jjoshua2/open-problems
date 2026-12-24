"""Entries of the U = 12 states with a two-body response: folders, pull request texts and the scripts for the account owner. Same layout as collect.py, submit_tp.py, page_tp.py and update_tp.py together.
response_entries.py collect out.json tag ...            package folders $F/F_tag, own measurement $F/U_tag.final, verifier check $F/U_tag.check, official runs $F/O_tag_1.json, _2, _combined
response_entries.py write out.json dir code_commit artifact_commit
response_entries.py commits out.json dir worktree out_folder            env AGENTS: the shared agents.json (research-index, agents/agents_json.py make)
F: folder of the runs (default runs-response)"""
import glob, hashlib, json, os, re, subprocess, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.dirname(here)]; F = os.environ.get("F", os.path.join(os.path.dirname(here), "runs-response")); DATE = "2026-12-24"
CODE = "https://github.com/jjoshua2/open-problems"; ART = "https://github.com/jjoshua2/qmbl-artifacts"
README = """# Conditioned propagator backflow with a two-body response on {iid}

Prepared by an AI system (Claude in Claude Code), not checked by a person.

**Energy {energy:.6f} ± {sigma:.6f} per site**, {measured}. {compare}

**State.** psi(x) = J(x) det[R(x) Phi] (c0 + sum_k c_k f_k(x)), with R(x) = P_x B(x) E(x).

The first part is one determinant for both spins together, times a Jastrow factor. Phi holds the {nel} occupied orbitals of a bond-centred stripe with its moments in the plane: charge period {period}, spin period {spin}, and {filling} electrons at the momenta 0, 1, 2 and 3 (in units of 2 pi / 6) across the ladder, where a translation also flips the in-plane moment. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

The bracket is a linear response. Each f_k is a sum over sites and nearest-neighbour bonds of a two-electron operator placed inside the determinant: density and spin correlations, hops next to a spectator electron, pair hops, and the one-electron terms. The operators are smoothed by the free band over an imaginary time of 0.4. With G(b, a) = [b Phi (R Phi)^-1 R g](b, a), where g and b are the two smoothing matrices, every f_k is a Wick product of entries of G. The coefficients are {ncoef} numbers that depend on the occupations of the two sites and on the place in the stripe. The bracket can move the zeros of the determinant, which a Jastrow factor can't.

Where the determinant vanishes to rounding (an entry of G above 1e7), psi is defined as zero.

The determinant part starts from the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)) and is the ansatz of our entries at U = 8 (pull requests 178 to 180), with t' added. A linear response of this kind was first used here in pull request 118 (scidis); the smoothed local operators are those of our 6x16 entry (pull request 225).

**Training.** First the determinant alone, then all numbers together by stochastic reconfiguration on a CPU, about 2,000 samples per step. For t' = -0.5 the response was found on 6x16, where the same stripe fits, and then trained on 6x48. The other cells were trained one after another on their own lattice, each starting from what the training had changed at a neighbouring t'. The first cells with charge periods 8 and 12 started from a response trained at t' = -0.1, times one number.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/wide/rbf_host_state.py` is the log psi for the verifier (double precision, compiled with g++ on first use; needs only numpy). `cbf.cpp` and `rbf.cpp` are the engine, `rtrain.py` the trainer, `rmeas.py` the measurement, `test_rbf.py` and `test_rgrad.py` the tests.
Code and checkpoint are Apache-2.0.

**Running the verifier.** It is a CPU host state, so a GPU doesn't help it. {timing} If you set `--chunk-size`, please use 8192 or more: a configuration has about {conn} connected ones, and smaller chunks split them into tiny calls. NetKet 3.22.4 skips the burn-in that `score` asks for (verifier pull request 4), so without that fix the chains' warm-up ends up in the samples.

## Measurement

{method}

## Checks

{checks}

## AI involvement

Claude in Claude Code wrote the code for the response with t', chose the stripes and fillings, trained the states and measured them. The account owner set the goal and the general direction.
"""
BODY = """**Instance:** {iid}
**System:** Conditioned propagator backflow with a two-body response (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

The state gives {energy:.5f} ± {sigma:.5f} per site. {compare_short} {meas}
{was}
It is one determinant for both spins, whose rows are hopped and mixed by gates that depend on the configuration, times a Jastrow factor (the ansatz of our U = 8 entries, pull requests 178 to 180, with t' added) and a linear response: a sum of smoothed two-electron operators on sites and bonds inside the determinant.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] {last}
"""
LIVE = {("48", -0.2): 203, ("48", -0.1): 202, ("48", 0.2): 201, ("48", 0.15): 200, ("48", 0.1): 199, ("48", 0.05): 198, ("48", 0.0): 197}
def warned(off):
    w = [[(g["name"], re.search(r"index (\S+)", str(g.get("detail")))) for g in o["gates"] if g["status"] == "warn"] for o in off]; names = sorted({n for x in w for n, _ in x})
    if not names: return "Every gate passes."
    if names == ["tails"] and all(w): return "Both have one warning, on heavy tails of the local energy (Hill index " + " and ".join(x[0][1][1] for x in w) + ")."
    return "Warnings: " + "; ".join(f"seed {o['seed']}: " + (", ".join(n for n, _ in x) or "none") for o, x in zip(off, w)) + "."
def collect(out, tags):
    import cbf, rbf, widen
    R = {}
    for tag in tags:
        f = f"{F}/F_{tag}"; inst = json.load(open(f"{f}/instance.json")); best = min(inst["rows"], key=lambda r: r["energy"]); L = inst["n_sites"]; st, Rs, c, c0, _ = rbf.load(f"{f}/state.npz"); g = st.geo; line = open(f"{F}/U_{tag}.final").read().strip(); m = re.search(r"E/site (\S+) \+- (\S+) var/L (\S+) Rhat (\S+) tau (\S+) n (\d+)", line); n = int(m[6]); own = (float(m[1]), float(m[2])); chk = open(f"{F}/U_{tag}.check").read()
        assert '"pass": true' in chk, tag; d = [float(x) for x in re.findall(r"difference (\S+) connected", chk)]; assert len(d) == 3 and max(d) < 1e-8, (tag, d); lp = float(re.search(r'"max_abs_dlog_abs": (\S+?),', chk)[1]); fill = np.rint(widen.filling(st) * g.ly / 16).astype(int); off = [json.load(open(q)) for q in sorted(glob.glob(f"{F}/O_{tag}_[12].json"))]
        log = "Prepared by an AI system (Claude in Claude Code), not checked by a person.\n\n== own measurement (rmeas.py): energy per site, error bar, variance per site, R-hat, samples ==\n" + re.sub(r"^\S+", "state.npz", line) + "\n\n== op_verify.py logpsi-check, then local energies of the engine against the verifier's Hamiltonian ==\n" + chk; nc = int(os.environ.get("NC", 256))
        method = f"Our own C++ sampler, chains in double precision, from the saved state: {nc} chains from random configurations, 24 sweeps of the determinant alone and 24 of the full state as burn-in, {n // nc} samples per chain two sweeps apart, a seed not used in training. R-hat {m[4]}. The error bar comes from the spread of the chain means."
        checks = [f"- `op_verify.py logpsi-check` passes on 48 configurations ({'no difference' if lp == 0 else f'largest difference {lp:.0e}'}).", f"- The engine's local energies agree with the verifier's Hamiltonian, t' included, to {max(d):.0e} on 3 configurations with every connected configuration.", "- On 4x4 with 2+2 electrons and t' = -0.35, over all 14,400 configurations, the two-electron operators match operators inserted into a separately written determinant, the local energies match a separately built Hamiltonian, and the samples follow the exact distribution of the state."]
        if os.path.exists(f"{F}/U_{tag}.crowd"): checks.append("- Chains started from extreme arrangements (all electrons packed as pairs, all holes in one block, up and down spins apart) reach the energy of chains from random starts.")
        m1 = re.search(r"E/site (\S+) \+- (\S+) .*? n (\d+)", open(f"{F}/U_{tag}.meas").read()); one = (float(m1[1]), float(m1[2])); zz = abs(own[0] - one[0]) / np.hypot(own[1], one[1]); assert own != one or os.environ.get("DRAFT"), tag
        method += f" An earlier run with another seed gives {one[0]:.6f} ± {one[1]:.6f} from {int(m1[3]):,} samples, {zz:.1f} combined error bars away."
        r = dict(z=zz, first=one, tag=tag, folder=f"hubbard-u12-tprime-response/6x{g.ly}_t{st.t2:g}", period=g.lam, spin=2 * g.lam if g.lam % 2 == 0 else f"{2 * g.lam} ({g.lam} together with a spin flip)", filling=", ".join(map(str, fill[:4])), nel=st.N, ncoef=int((np.unique(c) != 0).sum()), conn=re.search(r"connected (\d+)", chk)[1], listed=f"{best['energy'] / L:.4f}", listed_state=best["method_detail"].split(" +")[0], sha256=hashlib.sha256(open(f"{f}/state.npz", "rb").read()).hexdigest(), timing=os.environ.get("TIMING", ""), pr=LIVE.get((str(g.ly), st.t2)))
        if len(off) == 2:
            assert json.load(open(f"{F}/O_{tag}_combined.json"))["verified"], tag; e = [o["energy_per_site"] for o in off]; s = [o["sigma_per_site"] for o in off]; w = 1 / np.square(s); r.update(energy=float(np.dot(w, e) / w.sum()), sigma=float(w.sum() ** -.5), samples=sum(o["n_samples"] for o in off), sigma_method="blocking", measured="from two full runs of the verifier with different seeds", meas="It is the combination of two full runs of the verifier with different seeds.", checks="\n".join(checks + ["- Not run: `ed-gate`."]),
                method="The verifier's `score` with its default sampler and budget, twice, with seeds " + " and ".join(str(o["seed"]) for o in off) + ": " + " and ".join(f"{o['energy_per_site']:.6f} ± {o['sigma_per_site']:.6f}" for o in off) + ", combined with inverse-variance weights. Both runs qualify, and the verifier's `combine` calls them verified. " + warned(off) + " We ran it through `entry/score_ck.py`, which puts back the burn-in that NetKet 3.22.4 skips, writes a restart file, and doesn't round configurations that are integers already. The sampler, the checks and the statistics are the verifier's.\n\n" + method + f" It gives {own[0]:.6f} ± {own[1]:.6f}."); log += "\n\n== verifier score cards ==\n" + "\n".join(json.dumps(o, indent=1).replace("/home/claude/", "") for o in off)
        else: r.update(energy=own[0], sigma=own[1], samples=n, sigma_method="chains", measured="from our own sampling. **The verifier's full `score` has not been run on this state**", method=method, checks="\n".join(checks + ["- Not run: `score`, `score --second` and `ed-gate`."]), meas="It comes from our own sampling, on fresh chains that were not used in training. The verifier's full `score` has not been run on this state; its `logpsi-check` passes, and our local energies agree with its Hamiltonian.")
        r["gain"] = best["energy"] / L - r["energy"]
        if st.t2: r["compare"] = f"The listed value is {r['listed']} (Marino, Becca and Tocchio 2022, {r['listed_state']} state with Jastrow and backflow), so this is {r['gain']:.4f} per site lower."; r["compare_short"] = f"The listed value is {r['listed']} (Marino, Becca and Tocchio 2022), so this is {r['gain']:.4f} lower."
        else:
            gf = -182.065 / 288; w = (gf - r["energy"]) / r["sigma"]; assert g.ly == 48 and abs(w) > 3; r["compare"] = r["compare_short"] = f"The best verified entry is {best['energy'] / L:.5f} (pull request 31), so this is {r['gain']:.4f} per site lower. The listed fixed-node GFMC energy is {gf:.5f}; " + (f"this is {gf - r['energy']:.4f} below it, with a variational state." if w > 0 else f"this is {r['energy'] - gf:.4f} above it.")
        r["log"] = log; R[inst["instance_id"]] = r; print(inst["instance_id"], f"{r['energy']:.6f} {r['sigma']:.6f} listed {r['listed']} gain {r['gain']:.4f} ({r['gain'] / r['sigma']:.0f} sigma) lam {g.lam} fill {r['filling']} coefficients {r['ncoef']} official {len(off)} first {one[0]:.6f} {one[1]:.6f} z {zz:.2f}" + (" DISAGREE" if zz > 2.5 else ""))
    json.dump(R, open(out, "w"), indent=1)
META = '''system: "Conditioned propagator backflow with a two-body response (Claude Code)"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "Claude"
harness: "Claude Code"
instance: "{iid}"
energy_per_site: {energy:.6f}
sigma_per_site: {sigma:.6f}
sigma_method: "{sigma_method}"
samples: {samples}
state:
  framework: "python"
  entry_point: "research/hubbard-backflow/entry/wide/rbf_host_state.py:build"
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
  notes: "Rough share of the training and measuring of all the U = 12 cells with t' together, tests included."
paper: null
date: "{DATE}"
'''
NAME = "conditioned-propagator-backflow"
def write(src, out, code, art):
    """entry folders under out/submissions; new cells carry today's date, live ones (#197 to #203) keep their folder and date"""
    R = json.load(open(src))
    for iid, r in R.items():
        date = "2026-12-23" if r["pr"] else DATE; d = f"{out}/submissions/{iid}/{date}_jjoshua2_{NAME}"; os.makedirs(d, exist_ok=True); v = dict(r, iid=iid, CODE=CODE, ART=ART, code=code, art=art, DATE=date, hours=os.environ.get("HOURS", "4")); open(f"{d}/README.md", "w").write(README.format(**v)); open(f"{d}/metadata.yaml", "w").write(META.format(**v)); open(f"{d}/log.txt", "w").write(r["log"])
    print(len(R), "entries")
def cell(i): return i.split("_")[0].split("-")[1], (i.split("_t12_") + ["0"])[1]
def key(i): s, t = cell(i); return s, float(t)
def commits(src, out, wt):
    """one commit per entry in the worktree wt (upstream remote-tracking branch upstream/main): new cells on submit-...-two-body-response-DATE from upstream main, live ones on <live branch>-response on top of the live branch, whose
    ai_model line is kept. Writes entry/publish_u12.py and returns the texts. Nothing is pushed"""
    R = json.load(open(src)); git = lambda *a: subprocess.run(["git", "-C", wt, *a], check=True, text=True, stdout=subprocess.PIPE).stdout.strip(); E = []
    for i in sorted(R, key=key):
        r = R[i]; s, t = cell(i); live = f"submit-hubbard-{s}-u12-" + (f"tp{t.replace('-', 'm')}-" if t != "0" else "") + "conditioned-backflow-20261223"; date = "2026-12-23" if r["pr"] else DATE; rel = f"submissions/{i}/{date}_jjoshua2_{NAME}"; new = {k: open(f"{out}/{rel}/{k}").read() for k in ("README.md", "metadata.yaml", "log.txt")}; was = ""; last = "It replaces no earlier entry of ours."; br = live if r["pr"] else f"submit-hubbard-{s}-u12-tp{t.replace('-', 'm')}-two-body-response-{DATE.replace('-', '')}"
        if r["pr"]:
            git("fetch", "-q", "origin", live); git("checkout", "-q", "--detach", "FETCH_HEAD"); old = open(f"{wt}/{rel}/metadata.yaml").read(); e0, s0 = (float(re.search(k + r"_per_site: (\S+)", old)[1]) for k in ("energy", "sigma")); new["metadata.yaml"] = re.sub(r"^ai_model: .*$", lambda _: re.search(r"^ai_model: .*$", old, re.M)[0], new["metadata.yaml"], flags=re.M)
            k = new["README.md"].index("**State.**"); new["README.md"] = new["README.md"][:k] + f"**Updated {DATE}.** This state replaces the first one ({e0:.6f} ± {s0:.6f}), which had no response and was not trained on this lattice.\n\n" + new["README.md"][k:]; was = f"\nUpdated {DATE}: the first state here had {e0:.5f} ± {s0:.5f}. The new one has the response and was trained on this cell.\n"; last = "The earlier state of this entry is replaced in the same folder."
        else: git("checkout", "-q", "--detach", "upstream/main")
        os.makedirs(f"{wt}/{rel}", exist_ok=True)
        for k, v in new.items(): open(f"{wt}/{rel}/{k}", "w").write(v)
        open(f"{wt}/agents.json", "w").write(open(os.environ["AGENTS"]).read()); git("add", "-A", "submissions", "agents.json"); git("commit", "-qm", f"Hubbard {s}, U = 12, t' = {t}: propagator backflow with a two-body response\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"); git("branch", "-f", br + "-response" if r["pr"] else br)
        E.append(dict(pr=r["pr"], branch=br, sha=git("rev-parse", "HEAD"), meta=rel + "/metadata.yaml", title=f"Hubbard {s}, U = 12, t' = {t}, 1/8 holes: propagator backflow with a two-body response", body=BODY.format(**dict(r, iid=i, was=was, last=last)), readme=new["README.md"], metadata=new["metadata.yaml"], files=dict(new), live=e0 if r["pr"] else None, iid=i))
    keep = [{k: e[k] for k in ("pr", "branch", "sha", "meta", "title", "body")} for e in E]; open(f"{here}/publish_u12.py", "w").write(SCRIPT.replace("@@", json.dumps(keep, indent=1, ensure_ascii=False))); return R, E
SCRIPT = '''"""Publish the U = 12 states with a two-body response. Run by jjoshua2, with gh signed in: python3 publish_u12.py [--dry]
New cells: opens the pull request from the prepared branch. Live entries (197 to 203): moves the entry branch forward to the prepared commit, never forced, and replaces the pull request's title and text. It can be run again. --dry changes nothing."""
import json, subprocess, sys
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; dry = "--dry" in sys.argv
E = json.loads(r"""@@""")
def gh(*a, body=None): return json.loads(subprocess.run(["gh", "api", *a] + (["--input", "-"] if body is not None else []), check=True, text=True, stdout=subprocess.PIPE, input=json.dumps(body) if body is not None else None).stdout)
for e in E:
    br = e["branch"]; now = gh(f"repos/{R}/git/ref/heads/{br}")["object"]["sha"]; print(e["title"], flush=True)
    if e["pr"]:
        if now != e["sha"]: print("  ", "would move" if dry else "moved", br, now[:8], "to", e["sha"][:8]); dry or gh("-X", "PATCH", f"repos/{R}/git/refs/heads/{br}", body=dict(sha=e["sha"], force=False))
        print("   would update #%d" % e["pr"] if dry else "   updated " + gh("-X", "PATCH", f"repos/{UP}/pulls/{e['pr']}", body=dict(title=e["title"], body=e["body"]))["html_url"], flush=True); continue
    assert now == e["sha"], f"{br} is not at the commit that was shown"
    have = gh(f"repos/{UP}/pulls?state=open&head=jjoshua2:{br}")
    print("  ", have[0]["html_url"] + " (already open)" if have else "would open the pull request" if dry else gh(f"repos/{UP}/pulls", body=dict(title=e["title"], body=e["body"], head=f"jjoshua2:{br}", base="main"))["html_url"], flush=True)
'''
def texts(R, E, out):
    """folder for the batch: list, texts, entry folders, and the titles and texts of the pull requests as json"""
    os.makedirs(out, exist_ok=True); new = [e for e in E if not e["pr"]]; upd = [e for e in E if e["pr"]]
    def table(es, live): return "| Cell | t' | Ours, per site | First run | Apart | Listed | Lower by |" + (" Live now |" if live else "") + "\n|---|---|---|---|---|---|---|" + ("---|" if live else "") + "\n" + "\n".join("| {} | {} | {:.5f} ± {:.5f} | {:.5f} ± {:.5f} | {:.1f} | {} | {:.4f} |".format(*cell(e["iid"]), r["energy"], r["sigma"], *r["first"], r["z"], r["listed"], r["gain"]) + (f" {e['live']:.5f} (#{e['pr']}) |" if live else "") for e in es for r in [R[e["iid"]]])
    def full(es): return "".join(f"\n---\n\n## {e['iid']}" + (f" (#{e['pr']})" if e["pr"] else "") + f"\n\n**Title:** {e['title']}\n\n{e['body']}\n\n**README.md**\n\n" + e["readme"].replace("\n# ", "\n### ").replace("\n## ", "\n### ") + "\n**metadata.yaml**\n\n```\n" + e["metadata"] + "```\n" for e in es)
    note = "\nAll numbers come from our own sampling, on fresh chains. **The verifier's full `score` has not been run on any of these states, and every text says so.** Its `logpsi-check` passes on all of them and our local energies agree with its Hamiltonian. \"First run\" is a separate measurement with another seed, and \"Apart\" is the difference in combined error bars.\n"
    open(f"{out}/New-entries.md", "w").write(f"# {len(new)} new Hubbard entries at U = 12\n{note}\n" + table(new, False) + "\n" + full(new)); open(f"{out}/Updates.md", "w").write(f"# Updates of {len(upd)} open Hubbard entries at U = 12\n{note}\n" + table(upd, True) + "\n" + full(upd))
    J = lambda es: [{k: e[k] for k in ("pr", "iid", "branch", "sha", "meta", "title", "body")} for e in es]; json.dump(dict(new=J(new), updates=J(upd)), open(f"{out}/pull-requests.json", "w"), indent=1, ensure_ascii=False)
    for e in E:
        d = os.path.join(out, "updates" if e["pr"] else "", os.path.dirname(e["meta"])); os.makedirs(d, exist_ok=True)
        for k, v in e["files"].items(): open(f"{d}/{k}", "w").write(v)
    print(len(new), "new", len(upd), "updates", out)
if __name__ == "__main__":
    a = sys.argv
    if a[1] == "collect": collect(a[2], a[3:])
    elif a[1] == "write": write(*a[2:6])
    else: texts(*commits(a[2], a[3], a[4]), a[5])          # commits out.json dir worktree out_folder
