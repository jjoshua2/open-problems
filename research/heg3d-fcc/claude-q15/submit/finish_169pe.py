"""Write the AI model name into the 169-electron fcc entries on their submission branches, then print or open the pull requests. Run by jjoshua2, with gh signed in.
Usage: python3 the script "AI MODEL NAME" [--open] [--dry]
Without --open it opens nothing and prints the pages to press Create pull request on. With --open it opens them all. It can be run again."""
import base64, json, subprocess, sys, urllib.parse as U
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; name = sys.argv[1]; dry = "--dry" in sys.argv; op = "--open" in sys.argv
E = json.loads(r"""[
 {
  "branch": "submit-heg3d-fcc-169-169-0-rs30-capped-sjb-20261230",
  "meta": "submissions/HEG3D/fcc_169_P_169_0_30/2026-12-30_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 169 electrons, polarized, rs 30: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_169_P_169_0_30\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.02253485 \u00b1 0.00000018 hartree per electron. The listed value is -0.0224527(6), VMC (SJ) of Azadi and Drummond (2022), so this is 82.2 microhartree per electron lower. It is the combination of two accelerated runs on our own machine, one with each of the verifier's two samplers (all electrons move, one electron moves), 65,536 samples each. They use the verifier's `evaluate()` with the Metropolis moves and the local energy in our own C++ code, which was compared with the packaged state. The unmodified `score` was not run, and QMBL has not measured this state.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-169-169-0-rs40-capped-sjb-20261230",
  "meta": "submissions/HEG3D/fcc_169_P_169_0_40/2026-12-30_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 169 electrons, polarized, rs 40: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_169_P_169_0_40\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01758342 \u00b1 0.00000015 hartree per electron. The listed value is -0.0175196(5), VMC (SJ) of Azadi and Drummond (2022), so this is 63.8 microhartree per electron lower. It is the combination of two accelerated runs on our own machine, one with each of the verifier's two samplers (all electrons move, one electron moves), 65,536 samples each. They use the verifier's `evaluate()` with the Metropolis moves and the local energy in our own C++ code, which was compared with the packaged state. The unmodified `score` was not run, and QMBL has not measured this state.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-169-169-0-rs60-capped-sjb-20261230",
  "meta": "submissions/HEG3D/fcc_169_P_169_0_60/2026-12-30_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 169 electrons, polarized, rs 60: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_169_P_169_0_60\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01225529 \u00b1 0.00000010 hartree per electron. The listed value is -0.0122080(3), VMC (SJ) of Azadi and Drummond (2022), so this is 47.3 microhartree per electron lower. It is the combination of two accelerated runs on our own machine, one with each of the verifier's two samplers (all electrons move, one electron moves), 65,536 samples each. They use the verifier's `evaluate()` with the Metropolis moves and the local energy in our own C++ code, which was compared with the packaged state. The unmodified `score` was not run, and QMBL has not measured this state.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-169-169-0-rs70-capped-sjb-20261230",
  "meta": "submissions/HEG3D/fcc_169_P_169_0_70/2026-12-30_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 169 electrons, polarized, rs 70: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_169_P_169_0_70\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.01065506 \u00b1 0.00000009 hartree per electron. The listed value is -0.0106158(3), VMC (SJ) of Azadi and Drummond (2022), so this is 39.3 microhartree per electron lower. It is the combination of two accelerated runs on our own machine, one with each of the verifier's two samplers (all electrons move, one electron moves), 65,536 samples each. They use the verifier's `evaluate()` with the Metropolis moves and the local energy in our own C++ code, which was compared with the packaged state. The unmodified `score` was not run, and QMBL has not measured this state.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
 },
 {
  "branch": "submit-heg3d-fcc-169-169-0-rs80-capped-sjb-20261230",
  "meta": "submissions/HEG3D/fcc_169_P_169_0_80/2026-12-30_jjoshua2_capped-three-body-sjb/metadata.yaml",
  "title": "HEG3D fcc, 169 electrons, polarized, rs 80: capped three-body Slater-Jastrow-backflow",
  "body": "**Instance:** HEG3D/fcc_169_P_169_0_80\n**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.00942985 \u00b1 0.00000008 hartree per electron. The listed value is -0.0093933(3), VMC (SJ) of Azadi and Drummond (2022), so this is 36.5 microhartree per electron lower. It is the combination of two accelerated runs on our own machine, one with each of the verifier's two samplers (all electrons move, one electron moves), 65,536 samples each. They use the verifier's `evaluate()` with the Metropolis moves and the local energy in our own C++ code, which was compared with the packaged state. The unmodified `score` was not run, and QMBL has not measured this state.\n\nOne determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] It replaces no earlier entry of ours.\n"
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
