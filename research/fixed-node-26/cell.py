"""Take one cell through all steps: start from another cell's plain state, refit, forecast (committed and pushed before the test), test, joint
refit, energy from stored and from random starts.  Finished steps are skipped, so an interrupted run can be repeated.
If the source has a factor, the whole state is carried over and goes straight to the joint refit.

    python cell.py CELL rs source.npz N_source rs_source folder        CELL: 42 for 21 + 21 electrons, 21p for 21 with one spin
"""

import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def run(name, out, env, *command, partial=None):
    """one step; its output goes to <folder>/<name>.log, `out` is the file that shows that it is finished.  A step that writes its
    file again and again writes to `partial`, which gets its final name at the end."""
    if os.path.exists(out):
        return
    log = f"{FOLDER}/{name}.log"
    with open(log, "w") as f:
        command = [sys.executable, "-u", *map(str, command)]
        code = subprocess.run(command, cwd=HERE, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
    print(f"[{name}] " + open(log).read().strip().split("\n")[-1][:300], flush=True)
    if code:
        sys.exit(f"{name} failed, see {log}")
    if partial:
        os.rename(partial, out)


def publish(message, *files):
    def git(*a):
        for wait in (3, 10, 30, 0):  # someone else may hold the lock of the repository, or the network may be away
            if not subprocess.run(["git", *a], cwd=HERE, stdout=subprocess.DEVNULL).returncode:
                return
            time.sleep(wait)
        sys.exit("git " + a[0] + " failed")

    git("add", *files)
    git("commit", "-q", "-m", message + "\n\n" + os.environ.get("TRAILER", ""), "--", *files)
    git("push", "-q")


if __name__ == "__main__":
    CELL, RS, SOURCE, N1, RS1, FOLDER = sys.argv[1:7]
    N = int(CELL.rstrip("p"))
    env = {**os.environ, "NE": str(N), "NU": str(N if CELL.endswith("p") else N // 2), "RS": RS}
    os.makedirs(FOLDER, exist_ok=True)
    start, plain, dressed, joint = (f"{FOLDER}/{k}.npz" for k in ("start", "plain", "dressed", "joint"))
    report, final = f"data/forecast_{CELL}_{RS}.json", f"data/own_energy{CELL}_{RS}.npz"
    energy = [f"data/energy_{CELL}_{RS}_{k}.json" for k in ("stored", "random")]
    title = f"{N} {'polarized ' if CELL.endswith('p') else ''}electrons at rs {RS}"
    few = N > 50  # fewer samples per round of the joint refit: the energy per electron spreads less in a larger cell
    more = min(8, max(1, round((30 / float(RS)) ** 1.3)))  # and it spreads more at higher density

    run("start", start, env, "transfer.py", SOURCE, N1, RS1, start)
    partial = f"{FOLDER}/running.npz"
    if "D" in np.load(start).files:
        dressed = start
    else:
        run("plain", plain, env, "newton.py", start, partial, 12, 16 * more, "alone", partial=partial)
        if not os.path.exists(dressed):
            run("forecast", dressed, env, "forecast.py", "forecast", plain, dressed, 901, 48 * more, report)
            publish(f"Forecast for {title}, before sampling", report)
        if not os.path.exists(f"{FOLDER}/test.log"):
            run("test", f"{FOLDER}/test.done", env, "forecast.py", "test", dressed, 902, 48 * more, report)
            publish(f"Test of the forecast for {title}", report)
    run("joint", joint, env, "newton.py", dressed, partial, 10, (8 if few else 12) * more, "joint", partial=partial)
    run("stored", f"{HERE}/{energy[0]}", env, "measure.py", joint, 903, 256, 64 * more, "--out", energy[0])
    run("random", f"{HERE}/{energy[1]}", env, "measure.py", joint, 904, 256, 64 * more, "--random", "--out", energy[1])
    subprocess.run(["cp", joint, f"{HERE}/{final}"], check=True)
    publish(f"Refitted state and energy for {title}", final, *energy)
