"""update_tp.py results.json entries_dir worktree cell=PR ... : better states for entries that are already live. For each cell, a commit on top of the live entry branch (same folder and date; the ai_model line is kept as it is), on a branch
<live branch>-update, and entry/update_u12.py, which moves the live branches to those commits and replaces the pull request text. Nothing is pushed here. Prints the texts."""
import glob, json, os, re, subprocess, sys
R = json.load(open(sys.argv[1])); [R.pop(k) for k in ("date", "hours")]; ent, wt = sys.argv[2:4]; pr = dict(a.split("=") for a in sys.argv[4:]); here = os.path.dirname(os.path.abspath(__file__)); E = []
git = lambda *a: subprocess.run(["git", "-C", wt, *a], check=True, text=True, stdout=subprocess.PIPE).stdout.strip()
for i, r in R.items():
    t = i.split("_t12_")[1]; live = f"submit-hubbard-6x48-u12-tp{t.replace('-', 'm')}-conditioned-backflow-20261223"; git("fetch", "-q", "origin", live); git("checkout", "-q", "--detach", "FETCH_HEAD")
    d = f"{wt}/submissions/{i}/2026-12-23_jjoshua2_conditioned-propagator-backflow"; old = open(f"{d}/metadata.yaml").read(); src = glob.glob(f"{ent}/submissions/{i}/*")[0]; new = open(f"{src}/metadata.yaml").read(); e0 = float(re.search(r"energy_per_site: (\S+)", old)[1]); s0 = float(re.search(r"sigma_per_site: (\S+)", old)[1])
    model = re.search(r"^ai_model: .*$", old, re.M)[0]; new = re.sub(r"^ai_model: .*$", lambda _: model, new, flags=re.M).replace('date: "2026-12-24"', 'date: "2026-12-23"'); open(f"{d}/metadata.yaml", "w").write(new)
    p = r["period"]; note = f"**Updated 2026-12-24.** This state replaces the one of 2026-12-23 ({e0:.6f} ± {s0:.6f}), which had charge period 8 and was not trained on this lattice."
    if p == 8: note = f"**Updated 2026-12-24.** This state replaces the one of 2026-12-23 ({e0:.6f} ± {s0:.6f}), which was not trained on this lattice."
    txt = open(f"{src}/README.md").read(); k = txt.index("**State.**"); open(f"{d}/README.md", "w").write(txt[:k] + note + "\n\n" + txt[k:]); open(f"{d}/log.txt", "w").write(open(f"{src}/log.txt").read())
    git("add", "-A", "submissions"); git("commit", "-qm", f"Hubbard 6x48, U = 12, t' = {t}: a lower state\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"); git("branch", "-f", live + "-update"); full = r["sigma_method"] == "blocking"
    body = f"""**Instance:** {i}
**System:** Conditioned propagator backflow (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

The state gives {r['energy']:.5f} ± {r['sigma']:.5f} per site. The listed value is {r['listed']} (Marino, Becca and Tocchio 2022), so this is {r['gain']:.4f} lower. {'It is the combination of two full runs of the verifier.' if full else "It comes from our own sampling, on fresh chains that were not used in training. The verifier's full `score` has not finished on this state yet; its `logpsi-check` passes, and our local energies agree with its Hamiltonian."}

Updated 2026-12-24: the first state here had {e0:.5f} ± {s0:.5f}. The new one {'has charge period ' + str(p) + ' instead of 8 and ' if p != 8 else ''}was trained on this cell.

It is one determinant for both spins, whose rows are hopped and mixed by gates that depend on the configuration, times a Jastrow factor: the ansatz of our U = 8 entries (pull requests 178 to 180), with t' added.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] The earlier state of this entry is replaced in the same folder.
"""
    E.append(dict(pr=int(pr[t]), branch=live, sha=git("rev-parse", "HEAD"), title=f"Hubbard 6x48, U = 12, t' = {t}, 1/8 holes: conditioned propagator backflow", body=body)); print(f"\n## #{pr[t]}: {i}\n\n{e0:.5f} becomes {r['energy']:.5f} ± {r['sigma']:.5f}\n\n**Title:** {E[-1]['title']}\n\n{body}\n\n**README.md**\n\n" + open(f"{d}/README.md").read().replace("\n# ", "\n### ").replace("\n## ", "\n### "))
open(f"{here}/update_u12.py", "w").write('''"""Put the better U = 12 states on their live pull requests: moves each entry branch forward to its prepared commit (never forced) and replaces the pull request's title and text. Run by jjoshua2, with gh signed in.
Usage: python3 update_u12.py [--dry]      It can be run again."""
import json, subprocess, sys
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; dry = "--dry" in sys.argv
E = json.loads(r"""''' + json.dumps(E, indent=1, ensure_ascii=False) + '''""")
def gh(*a, **k): return subprocess.run(["gh", *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
for e in E:
    now = json.loads(gh("api", f"repos/{R}/git/ref/heads/{e['branch']}"))["object"]["sha"]
    if dry: print("would update", e["pr"], e["branch"], now[:8], "to", e["sha"][:8]); continue
    if now != e["sha"]: gh("api", "-X", "PATCH", f"repos/{R}/git/refs/heads/{e['branch']}", "--input", "-", input=json.dumps(dict(sha=e["sha"], force=False)))
    print("Updated:", json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/{e['pr']}", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"]))))["html_url"], flush=True)
''')
