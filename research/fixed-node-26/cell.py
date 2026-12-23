"""Take one cell through all steps: start from another cell's plain state, refit, forecast (committed and pushed before the test), test, joint
refit, energy from stored and from random starts.  Finished steps are skipped, so an interrupted run can be repeated.

    python cell.py N rs source_plain.npz N_source rs_source folder [first_step]
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PYTHON = sys.executable


def run(name, out, env, *command):
    """one step; its output goes to <folder>/<name>.log, `out` is the file that shows that it is finished"""
    if out and os.path.exists(out):
        return
    log = f"{FOLDER}/{name}.log"
    with open(log, "w") as f:
        code = subprocess.run(
            [PYTHON, "-u", *map(str, command)], cwd=HERE, env=env, stdout=f, stderr=subprocess.STDOUT
        ).returncode
    print(f"[{name}] " + open(log).read().strip().split("\n")[-1][:300], flush=True)
    if code:
        sys.exit(f"{name} failed, see {log}")


def publish(message, *files):
    git = lambda *a: subprocess.run(["git", *a], cwd=HERE, check=True, stdout=subprocess.DEVNULL)
    git("add", *files)
    git("commit", "-q", "-m", message + "\n\n" + os.environ.get("TRAILER", ""), "--", *files)
    git("push", "-q")


if __name__ == "__main__":
    N, RS, SOURCE, N1, RS1, FOLDER = sys.argv[1:7]
    os.makedirs(FOLDER, exist_ok=True)
    env = {**os.environ, "NE": N, "RS": RS}
    start, plain, dressed, joint = (f"{FOLDER}/{k}.npz" for k in ("start", "plain", "dressed", "joint"))
    report, final = f"data/forecast_{N}_{RS}.json", f"data/own_energy{N}_{RS}.npz"
    run("start", start, env, "transfer.py", SOURCE, N1, RS1, start)
    run("plain", plain, env, "newton.py", start, plain, 12, 16, "alone")
    if not os.path.exists(dressed):
        run("forecast", dressed, env, "forecast.py", "forecast", plain, dressed, 901, 48, report)
        publish(f"Forecast for {N} electrons at rs {RS}, before sampling", report)
        run("test", None, env, "forecast.py", "test", dressed, 902, 48, report)
        publish(f"Test of the forecast for {N} electrons at rs {RS}", report)
    run("joint", joint, env, "newton.py", dressed, joint, 10, 12, "joint")
    run("stored", f"{FOLDER}/joint_e903.npz", env, "measure.py", joint, 903, 256, 64)
    run("random", f"{FOLDER}/joint_e904.npz", env, "measure.py", joint, 904, 256, 48, "random")
    if not os.path.exists(f"{HERE}/{final}"):
        subprocess.run(["cp", joint, f"{HERE}/{final}"], check=True)
        publish(f"Refitted state for {N} electrons at rs {RS}", final)
