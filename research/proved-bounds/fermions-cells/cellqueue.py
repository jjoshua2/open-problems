"""python3 queue.py LIST WORKERS : runs cell.py and cellproof.py for each line "name json [schedule]" of LIST; skips names whose log has a proof."""
import subprocess, sys, os, time, threading
L, W = sys.argv[1], int(sys.argv[2])
lock = threading.Lock(); started = {"P4x8_14_8"}
def nxt():
    with lock:
        for l in open(L):
            l = l.strip()
            if not l or l[0] == "#": continue
            n = l.split()[0]
            log = f"/tmp/hub/logs/{n}.log"
            if n in started or (os.path.exists(log) and "E0/V >=" in open(log).read()): continue
            started.add(n); return l
def work():
    while True:
        l = nxt()
        if l is None:
            time.sleep(20); continue
        n, q, *s = l.split("\t")
        with open(f"/tmp/hub/logs/{n}.log", "w") as f:
            subprocess.run([sys.executable, "cell.py", n, q, *s], stdout=f, stderr=f)
            subprocess.run([sys.executable, "cellproof.py", n], stdout=f, stderr=f)
for i in range(W): threading.Thread(target=work).start(); time.sleep(15)
