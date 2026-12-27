import json, sys, glob
for f in sorted(glob.glob("res/*_v3.jsonl")):
    r = {x["set"]: x for x in map(json.loads, open(f))}; print(f)
    for b in ("J", "J+DH", "J+BF1", "J+DH+BF1", "J+DH+BF1+BF2"):
        if b not in r: continue
        e = r[b]["E"] - r[b]["E0"]; print("  %-14s left %.5f t (%.2f%% of E)  removes, %% of that:" % (b, e, 100 * e / abs(r[b]["E0"])), "  ".join("%s %.2f" % (t, 100 * (r[b]["E"] - r[b + "+" + t]["E"]) / e) for t in ("HEG", "HSS", "E", "M", "Q", "E+M+Q") if b + "+" + t in r))
