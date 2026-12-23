import json
for l in open('fam_results.jsonl'):
    r=json.loads(l); print(f"{r['family']:10s} {r['ext']} N{r['N']:3d} {r['param']:5.2f} e={r['e']:.5f} S {r['S']['k']} {r['S']['omega']:.3f}({r['S']['se']:.3f}) T {r['T']['k']} {r['T']['omega']:.3f}({r['T']['se']:.3f}) S/T {r['ratio']:.2f}")
