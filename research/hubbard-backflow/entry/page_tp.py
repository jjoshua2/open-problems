"""page_tp.py results.json : one pull request per cell. Writes entry/finish_u12.py (it fills in the AI model name on the submission branches and prints or opens the pull requests) and prints every title and body."""
import json, os, sys
R = json.load(open(sys.argv[1])); date = R.pop("date"); R.pop("hours"); here = os.path.dirname(os.path.abspath(__file__))
def branch(i): t = i.split("_t12_")[1]; return f"submit-hubbard-{i.split('_')[0].split('-')[1]}-u12-tp{t.replace('-', 'm')}-conditioned-backflow-{date.replace('-', '')}"
def text(i):
    r = R[i]; s, t = i.split("_")[0].split("-")[1], i.split("_t12_")[1]; full = r["sigma_method"] == "blocking"
    meas = "It is the combination of two full runs of the verifier with different seeds." if full else "It comes from our own sampling, on fresh chains that were not used in training. The verifier's full `score` has not finished on this state yet; its `logpsi-check` passes, and our local energies agree with its Hamiltonian."
    return f"Hubbard {s}, U = 12, t' = {t}, 1/8 holes: conditioned propagator backflow", f"""**Instance:** {i}
**System:** Conditioned propagator backflow (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

The state gives {r['energy']:.5f} ± {r['sigma']:.5f} per site. The listed value is {r['listed']} (Marino, Becca and Tocchio 2022), so this is {r['gain']:.4f} lower. {meas}

It is one determinant for both spins, whose rows are hopped and mixed by gates that depend on the configuration, times a Jastrow factor: the ansatz of our U = 8 entries (pull requests 178 to 180), with t' added.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] It replaces no earlier entry of ours.
"""
ids = sorted(R, key=lambda i: (i.split("_")[0], float(i.rsplit("_", 1)[1])))
if __name__ == "__main__":
    E = [dict(branch=branch(i), meta=f"submissions/{i}/{date}_jjoshua2_conditioned-propagator-backflow/metadata.yaml", title=text(i)[0], body=text(i)[1]) for i in ids]
    open(f"{here}/finish_u12.py", "w").write('''"""Write the AI model name into the U = 12 entries on their submission branches, then print or open the pull requests. Run by jjoshua2, with gh signed in.
Usage: python3 finish_u12.py "AI MODEL NAME" [--open] [--dry]
Without --open it opens nothing and prints the pages to press Create pull request on. With --open it opens them all. It can be run again."""
import base64, json, subprocess, sys, urllib.parse as U
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; name = sys.argv[1]; dry = "--dry" in sys.argv; op = "--open" in sys.argv
E = json.loads(r"""''' + json.dumps(E, indent=1, ensure_ascii=False) + '''""")
def gh(*a, **k): return subprocess.run(["gh", *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def get(p, br): f = json.loads(gh("api", f"repos/{R}/contents/{p}?ref={br}")); return base64.b64decode(f["content"]).decode(), f["sha"]
def put(p, br, new, sha, msg):
    if dry: print("would change", br, p); return
    gh("api", "-X", "PUT", f"repos/{R}/contents/{p}", "--input", "-", input=json.dumps(dict(message=msg, content=base64.b64encode(new.encode()).decode(), sha=sha, branch=br)))
if __name__ == "__main__":
    for e in E:
        br = e["branch"]; t, sha = get(e["meta"], br); new = t.replace('ai_model: "FILL IN"', f"ai_model: {json.dumps(name)}")
        if new != t: put(e["meta"], br, new, sha, "Name the AI model")
        t, sha = get("agents.json", br)
        if name not in json.loads(t)["models"]:
            a = t.index('"models": {') + len('"models": {'); put("agents.json", br, t[:a] + f"\\n    {json.dumps(name)}: []," + t[a:], sha, "List the AI model")
        if op and not dry:
            have = json.loads(gh("api", f"repos/{UP}/pulls?state=open&head=jjoshua2:{br}"))
            print(have[0]["html_url"] + " (already open)" if have else json.loads(gh("api", f"repos/{UP}/pulls", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"], head=f"jjoshua2:{br}", base="main"))))["html_url"], flush=True)
        else: print(f"\\n{e['title']}\\nhttps://github.com/{UP}/compare/main...jjoshua2:open-problems:{br}?quick_pull=1&title=" + U.quote(e["title"], safe="") + "&body=" + U.quote(e["body"], safe=""), flush=True)
''')
    for e in E: print(f"\n## {e['branch']}\n\n**Title:** {e['title']}\n\n{e['body']}")
