"""Write the AI model name into the 3D electron gas entries on their submission branches, then print or open the pull requests. Run by jjoshua2, with gh signed in.
Usage: python3 finish_heg3d_a.py "AI MODEL NAME" [--open] [--dry]
Without --open it opens nothing and prints the pages to press Create pull request on. With --open it opens them all. It can be run again."""
import base64, json, subprocess, sys, urllib.parse as U
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; name = sys.argv[1]; dry = "--dry" in sys.argv; op = "--open" in sys.argv
E = json.loads(r"""[
 {
  "branch": "submit-heg3d-sc114-10-sjb-three-body-20261224",
  "meta": "submissions/HEG3D/sc_114_P_57_57_10/2026-12-24_jjoshua2_sjb-capped-three-body/metadata.yaml",
  "title": "Electron gas, 3D cube, N = 114, rs = 10, unpolarized: Slater-Jastrow-backflow with a capped three-body factor",
  "body": "**Instance:** HEG3D/sc_114_P_57_57_10\n**System:** Slater-Jastrow-backflow + capped three-body Jastrow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -53564.8 ± 1.1 microhartree per electron. The listed value is -52760 ± 10 (Kwon, Ceperley and Martin 1998, Slater-Jastrow without backflow), so this is 805 lower. It comes from two runs of 65,536 samples after the fit, one with all-electron and one with one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops, and no gate failed. An official run has not been made.\n\nThe state is a product of plane-wave determinants of backflow coordinates, pair terms, plane-wave terms for charge and spin, and a three-body term that is capped for each electron. Without the cap such a term can hide weight where electrons crowd together, so we also started 186 chains from crowded configurations. All of them relaxed to the ordinary state.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-sc114-5-sjb-three-body-20261224",
  "meta": "submissions/HEG3D/sc_114_P_57_57_5/2026-12-24_jjoshua2_sjb-capped-three-body/metadata.yaml",
  "title": "Electron gas, 3D cube, N = 114, rs = 5, unpolarized: Slater-Jastrow-backflow with a capped three-body factor",
  "body": "**Instance:** HEG3D/sc_114_P_57_57_5\n**System:** Slater-Jastrow-backflow + capped three-body Jastrow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -75802.8 ± 2.7 microhartree per electron. The listed value is -74335 ± 15 (Kwon, Ceperley and Martin 1998, Slater-Jastrow without backflow), so this is 1468 lower. It comes from two runs of 65,536 samples after the fit, one with all-electron and one with one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops, and no gate failed. An official run has not been made.\n\nThe state is a product of plane-wave determinants of backflow coordinates, pair terms, plane-wave terms for charge and spin, and a three-body term that is capped for each electron. Without the cap such a term can hide weight where electrons crowd together, so we also started 186 chains from crowded configurations. All of them relaxed to the ordinary state.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-sc114-1-sjb-three-body-20261224",
  "meta": "submissions/HEG3D/sc_114_P_57_57_1/2026-12-24_jjoshua2_sjb-capped-three-body/metadata.yaml",
  "title": "Electron gas, 3D cube, N = 114, rs = 1, unpolarized: Slater-Jastrow-backflow with a capped three-body factor",
  "body": "**Instance:** HEG3D/sc_114_P_57_57_1\n**System:** Slater-Jastrow-backflow + capped three-body Jastrow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives 599798.2 ± 21.6 microhartree per electron. The listed value is 603950 ± 250 (Kwon, Ceperley and Martin 1998, Slater-Jastrow without backflow), so this is 4152 lower. It comes from two runs of 65,536 samples after the fit, one with all-electron and one with one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops, and no gate failed. An official run has not been made.\n\nThe state is a product of plane-wave determinants of backflow coordinates, pair terms, plane-wave terms for charge and spin, and a three-body term that is capped for each electron. Without the cap such a term can hide weight where electrons crowd together, so we also started 186 chains from crowded configurations. All of them relaxed to the ordinary state.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-sc162-5-sjb-three-body-20261224",
  "meta": "submissions/HEG3D/sc_162_P_81_81_5/2026-12-24_jjoshua2_sjb-capped-three-body/metadata.yaml",
  "title": "Electron gas, 3D cube, N = 162, rs = 5, unpolarized: Slater-Jastrow-backflow with a capped three-body factor",
  "body": "**Instance:** HEG3D/sc_162_P_81_81_5\n**System:** Slater-Jastrow-backflow + capped three-body Jastrow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -77455.1 ± 1.9 microhartree per electron. The listed value is -76190 ± 15 (Kwon, Ceperley and Martin 1998, Slater-Jastrow without backflow), so this is 1265 lower. It comes from two runs of 65,536 samples after the fit, one with all-electron and one with one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops, and no gate failed. An official run has not been made.\n\nThe state is a product of plane-wave determinants of backflow coordinates, pair terms, plane-wave terms for charge and spin, and a three-body term that is capped for each electron. Without the cap such a term can hide weight where electrons crowd together, so we also started 186 chains from crowded configurations. All of them relaxed to the ordinary state.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-sc162-1-sjb-three-body-20261224",
  "meta": "submissions/HEG3D/sc_162_P_81_81_1/2026-12-24_jjoshua2_sjb-capped-three-body/metadata.yaml",
  "title": "Electron gas, 3D cube, N = 162, rs = 1, unpolarized: Slater-Jastrow-backflow with a capped three-body factor",
  "body": "**Instance:** HEG3D/sc_162_P_81_81_1\n**System:** Slater-Jastrow-backflow + capped three-body Jastrow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives 555085.4 ± 14.0 microhartree per electron. The listed value is 558100 ± 200 (Kwon, Ceperley and Martin 1998, Slater-Jastrow without backflow), so this is 3015 lower. It comes from two runs of 65,536 samples after the fit, one with all-electron and one with one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops, and no gate failed. An official run has not been made.\n\nThe state is a product of plane-wave determinants of backflow coordinates, pair terms, plane-wave terms for charge and spin, and a three-body term that is capped for each electron. Without the cap such a term can hide weight where electrons crowd together, so we also started 186 chains from crowded configurations. All of them relaxed to the ordinary state.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 }
]""")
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
            a = t.index('"models": {') + len('"models": {'); put("agents.json", br, t[:a] + f"\n    {json.dumps(name)}: []," + t[a:], sha, "List the AI model")
        if op and not dry:
            have = json.loads(gh("api", f"repos/{UP}/pulls?state=open&head=jjoshua2:{br}"))
            print(have[0]["html_url"] + " (already open)" if have else json.loads(gh("api", f"repos/{UP}/pulls", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"], head=f"jjoshua2:{br}", base="main"))))["html_url"], flush=True)
        else: print(f"\n{e['title']}\nhttps://github.com/{UP}/compare/main...jjoshua2:open-problems:{br}?quick_pull=1&title=" + U.quote(e["title"], safe="") + "&body=" + U.quote(e["body"], safe=""), flush=True)
