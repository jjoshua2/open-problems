"""Write the AI model name into the 181-electron fcc entries on their submission branches, then print or open the pull requests. Run by jjoshua2, with gh signed in.
Usage: python3 the script "AI MODEL NAME" [--open] [--dry]
Without --open it opens nothing and prints the pages to press Create pull request on. With --open it opens them all. It can be run again."""
import base64, json, subprocess, sys, urllib.parse as U
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; name = sys.argv[1]; dry = "--dry" in sys.argv; op = "--open" in sys.argv
E = json.loads(r"""[
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs30-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_30/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 30: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_30\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.02251024 \u00b1 0.00000019 hartree per electron. The listed value is -0.0224736(4), VMC (SJB) of Azadi and Drummond (2022), so this is 36.6 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs40-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_40/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 40: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_40\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01756905 \u00b1 0.00000014 hartree per electron. The listed value is -0.0175354(4), VMC (SJB) of Azadi and Drummond (2022), so this is 33.7 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs50-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_50/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 50: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_50\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01442540 \u00b1 0.00000009 hartree per electron. The listed value is -0.0143712(4), VMC (SJ) of Azadi and Drummond (2022), so this is 54.2 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs60-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_60/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 60: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_60\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01224833 \u00b1 0.00000011 hartree per electron. The listed value is -0.0122180(3), VMC (SJB) of Azadi and Drummond (2022), so this is 30.3 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs70-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_70/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 70: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_70\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01064968 \u00b1 0.00000009 hartree per electron. The listed value is -0.0106097(3), VMC (SJ) of Azadi and Drummond (2022), so this is 40.0 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs80-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_80/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 80: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_80\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.00942554 \u00b1 0.00000008 hartree per electron. The listed value is -0.0094012(2), VMC (SJB) of Azadi and Drummond (2022), so this is 24.3 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-181-181-0-rs100-capped-sjb-20261225",
  "meta": "submissions/HEG3D/fcc_181_P_181_0_100/2026-12-25_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 181 electrons, polarized, rs 100: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_181_P_181_0_100\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.00767222 \u00b1 0.00000006 hartree per electron. The listed value is -0.0076512(2), VMC (SJB) of Azadi and Drummond (2022), so this is 21.0 microhartree per electron lower. It is the combination of two runs of the verifier's `evaluate()` with different seeds and moves, 65,536 samples each, with its inner loops (the Metropolis moves and the local energy) in our own C++ code. The unmodified `score` was not run.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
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
            have = json.loads(gh("api", f"repos/{UP}/pulls?state=all&head=jjoshua2:{br}"))
            print(have[0]["html_url"] + f" (already there, {have[0]['state']})" if have else json.loads(gh("api", f"repos/{UP}/pulls", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"], head=f"jjoshua2:{br}", base="main"))))["html_url"], flush=True)
        else: print(f"\n{e['title']}\nhttps://github.com/{UP}/compare/main...jjoshua2:open-problems:{br}?quick_pull=1&title=" + U.quote(e["title"], safe="") + "&body=" + U.quote(e["body"], safe=""), flush=True)
