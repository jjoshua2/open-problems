"""python3 sched.py LIST : lines "memory_GB <tab> name <tab> command"; runs them in order within 13.5 GB and 4 programs; done when logs/name.done exists. The list may grow."""
import subprocess, sys, os, time
L = sys.argv[1]; run = {}
BUDGET, SLOTS = float(sys.argv[2]), int(sys.argv[3])
base = {}                                                 # programs of an earlier sched.py: pid -> (name, memory)
for l in open(L):
    m, n, _ = l.split("\t")
    p = subprocess.run(["pgrep", "-f", f"^/bin/bash ./(one|family|more9).sh {n.replace("_more","")} "], capture_output=True, text=True).stdout.split()
    if p: base[int(p[0])] = n, float(m)
print(base, flush=True)
alive = lambda p: os.path.exists(f"/proc/{p}")
while True:
    for n in [n for n, (p, m) in run.items() if p.poll() is not None]:
        open(f"/tmp/hub/logs/{n}." + ("done" if run[n][0].returncode == 0 else "failed"), "w").close(); del run[n]
    for p in [p for p in base if not alive(p)]:
        open(f"/tmp/hub/logs/{base[p][0]}.done", "w").close(); del base[p]
    used, slots = sum(m for _, m in run.values()) + sum(m for _, m in base.values()), len(run) + len(base)
    for l in open(L):
        if l[0] == "#" or not l.strip(): continue
        m, n, c = l.rstrip("\n").split("\t"); m = float(m)
        if n in run or n in [x for x, _ in base.values()] or any(os.path.exists(f"/tmp/hub/logs/{n}.{x}") for x in ("done", "failed")): continue
        if slots < SLOTS and used + m <= BUDGET:
            run[n] = subprocess.Popen(c, shell=True, stdout=open(f"/tmp/hub/logs/{n}.log", "w"), stderr=subprocess.STDOUT, cwd="/tmp/hub/fw"), m
            used += m; slots += 1
        elif slots < SLOTS and m >= 6: break            # keep room for a large one
    time.sleep(10)
