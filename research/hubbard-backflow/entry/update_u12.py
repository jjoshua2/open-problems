"""Put the better U = 12 states on their live pull requests: moves each entry branch forward to its prepared commit (never forced) and replaces the pull request's title and text. Run by jjoshua2, with gh signed in.
Usage: python3 update_u12.py [--dry]      It can be run again."""
import json, subprocess, sys
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; dry = "--dry" in sys.argv
E = json.loads(r"""[
 {
  "pr": 203,
  "branch": "submit-hubbard-6x48-u12-tpm0.2-conditioned-backflow-20261223",
  "sha": "09a4067b2bb65b89ac9a871be3b57ad3716cdcf7",
  "title": "Hubbard 6x48, U = 12, t' = -0.2, 1/8 holes: conditioned propagator backflow",
  "body": "**Instance:** Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2\n**System:** Conditioned propagator backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.62463 ± 0.00014 per site. The listed value is -0.6113 (Marino, Becca and Tocchio 2022), so this is 0.0133 lower. It comes from our own sampling, on fresh chains that were not used in training. The verifier's full `score` has not finished on this state yet; its `logpsi-check` passes, and our local energies agree with its Hamiltonian.\n\nUpdated 2026-12-24: the first state here had -0.61578 ± 0.00013. The new one has charge period 4 instead of 8 and was trained on this cell.\n\nIt is one determinant for both spins, whose rows are hopped and mixed by gates that depend on the configuration, times a Jastrow factor: the ansatz of our U = 8 entries (pull requests 178 to 180), with t' added.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] The earlier state of this entry is replaced in the same folder.\n"
 },
 {
  "pr": 202,
  "branch": "submit-hubbard-6x48-u12-tpm0.1-conditioned-backflow-20261223",
  "sha": "23d0230a7715822349165b3a4c68fcfad0b69160",
  "title": "Hubbard 6x48, U = 12, t' = -0.1, 1/8 holes: conditioned propagator backflow",
  "body": "**Instance:** Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1\n**System:** Conditioned propagator backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.62332 ± 0.00013 per site. The listed value is -0.6147 (Marino, Becca and Tocchio 2022), so this is 0.0086 lower. It comes from our own sampling, on fresh chains that were not used in training. The verifier's full `score` has not finished on this state yet; its `logpsi-check` passes, and our local energies agree with its Hamiltonian.\n\nUpdated 2026-12-24: the first state here had -0.62203 ± 0.00011. The new one has charge period 4 instead of 8 and was trained on this cell.\n\nIt is one determinant for both spins, whose rows are hopped and mixed by gates that depend on the configuration, times a Jastrow factor: the ansatz of our U = 8 entries (pull requests 178 to 180), with t' added.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] The earlier state of this entry is replaced in the same folder.\n"
 },
 {
  "pr": 201,
  "branch": "submit-hubbard-6x48-u12-tp0.2-conditioned-backflow-20261223",
  "sha": "772d6c72b4c6fa3a5f14a66c2f370a1a4131af3e",
  "title": "Hubbard 6x48, U = 12, t' = 0.2, 1/8 holes: conditioned propagator backflow",
  "body": "**Instance:** Hubbard/rectangular-6x48_288_P_126_12_t12_0.2\n**System:** Conditioned propagator backflow (Claude Code)\n**AI involvement:** ai\n**AI model and harness:** as named in `metadata.yaml`, Claude Code\n\nThe state gives -0.65936 ± 0.00011 per site. The listed value is -0.6562 (Marino, Becca and Tocchio 2022), so this is 0.0032 lower. It comes from our own sampling, on fresh chains that were not used in training. The verifier's full `score` has not finished on this state yet; its `logpsi-check` passes, and our local energies agree with its Hamiltonian.\n\nUpdated 2026-12-24: the first state here had -0.65769 ± 0.00012. The new one has charge period 12 instead of 8 and was trained on this cell.\n\nIt is one determinant for both spins, whose rows are hopped and mixed by gates that depend on the configuration, times a Jastrow factor: the ansatz of our U = 8 entries (pull requests 178 to 180), with t' added.\n\n- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.\n- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.\n- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.\n- [x] The earlier state of this entry is replaced in the same folder.\n"
 }
]""")
def gh(*a, **k): return subprocess.run(["gh", *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
for e in E:
    now = json.loads(gh("api", f"repos/{R}/git/ref/heads/{e['branch']}"))["object"]["sha"]
    if dry: print("would update", e["pr"], e["branch"], now[:8], "to", e["sha"][:8]); continue
    if now != e["sha"]: gh("api", "-X", "PATCH", f"repos/{R}/git/refs/heads/{e['branch']}", "--input", "-", input=json.dumps(dict(sha=e["sha"], force=False)))
    print("Updated:", json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/{e['pr']}", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"]))))["html_url"], flush=True)
