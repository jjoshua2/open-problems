import numpy as np, sys
exec(open("scanrw.py").read().split("report(\"base")[0])
report("base", tw0, 0)
for cc in (0.15, 0.2, 0.25, 0.3, 0.35, 0.4):
    report(f"signed c={cc}", tw0, cc)
for ft in (0.8, 0.9, 1.1):
    tw = tw0.copy(); tw[0] *= ft; report(f"t x{ft}", tw, 0)
for fs in (0.5, 0.75, 1.25):
    tw = tw0.copy(); tw[3] *= fs; report(f"s x{fs}", tw, 0)
for fk in (0.5, 2, 4):
    tw = tw0.copy(); tw[7] *= fk; report(f"k x{fk}", tw, 0)
for fq in (0.5, 2):
    tw = tw0.copy(); tw[2] *= fq; report(f"q x{fq}", tw, 0)
