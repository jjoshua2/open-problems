"""One line per cell: printed floor, the referee's own optimum, the floor registered now, and whether registering it helps."""
import csv, re, sys
sys.argv = ["x"]
sys.path.insert(0, "/tmp"); sys.path.insert(0, "/tmp/brk_c")
import gaps
mine = {}
for l in open("/tmp/brk_c/floors_check.log"):
    m = re.match(r"(Hubbard/\S+)\s+printed (\S+) mine (\S+) slack (\S+) author: (.*?) \| mine", l)
    if m: mine[m[1]] = (m[2], m[3], m[4], m[5])
out = []
for r in csv.DictReader(open("/tmp/brk_c/floors_author.csv")):
    i = r["instance"]; f, v, s, how = mine[i]
    assert float(f) == float(r["floor"])
    b = gaps.best.get(i)
    st = "register" if b is None or float(f) > b[0] else "valid, but the registry has a better floor" + ("" if r["better"] == "no" else " by now")
    out.append([i, r["floor"], v, "" if b is None else b[0], "" if b is None else b[2], how, st])
w = csv.writer(open("/home/user/open-problems/research/proved-bounds/fermions/breaker/verdict.csv", "w"))
w.writerow(["instance", "printed_floor", "referee_value", "registered_now", "registered_method", "certificates", "verdict"]); w.writerows(out)
import collections
print(collections.Counter(o[-1] for o in out))
print([o[0][8:] for o in out if o[-1].endswith("by now")])
