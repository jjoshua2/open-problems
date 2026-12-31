"""python finish_all.py folder worktree     collects every run of the sums of images from GitHub, prints the energies, and writes a submission folder per finished cell into a checkout of the leaderboard's upstream main.
One entry per system: the state with the lowest sampled energy.  Nothing is committed or pushed.  Needs gh.  Run it again when more jobs are done."""
import glob, io, json, os, subprocess, sys, zipfile, numpy as np
R = "repos/jjoshua2/open-problems/actions"; h = os.path.dirname(os.path.abspath(__file__)); out, wt = map(os.path.abspath, sys.argv[1:3]); gh = lambda p: subprocess.run(["gh", "api", p], capture_output=True, check=True).stdout
RUNS = json.load(open(h + "/runs.json"))
for run in RUNS:
    page = json.loads(gh(f"{R}/runs/{run}/artifacts?per_page=100"))["artifacts"]
    for a in page:
        d = f"{out}/{run}/{a['name']}"
        if not os.path.isdir(d): os.makedirs(d); zipfile.ZipFile(io.BytesIO(gh(f"{R}/artifacts/{a['id']}/zip"))).extractall(d)
    jobs = json.loads(gh(f"{R}/runs/{run}/jobs?per_page=100"))["jobs"]; print(run, RUNS[run]["what"], "|", sum(j["status"] == "completed" for j in jobs), "of", len(jobs), "jobs done,", sum(j["conclusion"] == "failure" for j in jobs), "failed")
best = {}
for run in RUNS:
    for cell, c in RUNS[run]["cells"].items():
        F = sorted(glob.glob(f"{out}/{run}/*/{c['files']}"))
        if not F: continue
        A = [(lambda e: e[:, e.shape[1] // 4:])(np.load(f)["o"][..., 4] / c["sites"]) for f in F]; M = np.concatenate([a.mean(1) for a in A]); m = np.concatenate([a.ravel() for a in A]).mean(); s = M.std(ddof=1) / len(M)**.5; cards = [p for p in sorted(glob.glob(f"{out}/{c['cards']}")) if os.path.getsize(p)] if c.get("cards") else []
        print("  %-10s %d runs, %.6f(%.6f), forecast %s, verifier %s" % (cell, len(F), m, s, c["forecast"], [(lambda q: (round(q["energy_per_site"], 6), round(q["sigma_per_site"], 6), q["qualified"]))(json.load(open(p))) for p in cards]))
        if m < best.get(c["system"], (0,))[0]: best[c["system"]] = (m, cell, f"{out}/{run}/*/{c['files']}", run, cards)
for system, (m, cell, files, run, cards) in best.items():
    if not glob.glob(f"{h}/states/{cell}.npz") or f'"{cell}"' not in open(h + "/finish.py").read(): print(system, "best is", cell, "- a state from a job: copy prepare_*/*.npz and .json to states/%s.npz and .json, run check.sh with its name in finish.py, commit and push, then run this again" % cell); continue
    q = subprocess.run([sys.executable, h + "/finish.py", cell, files, f"https://github.com/jjoshua2/open-problems/actions/runs/{run}", wt, *cards], capture_output=True, text=True); print(system, cell, q.stdout.strip() or q.stderr.strip()[-300:])
