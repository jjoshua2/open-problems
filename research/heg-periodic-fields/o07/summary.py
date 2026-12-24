"""Summarize O-07 diagnostics: local contrast (pp) and distance-binned connected correlations (1e-6)."""
import json, glob, os, sys
import numpy as np
D = 'o07/data'
def f(v, s=1, nd=2):
    return f"{v[0]*s:+.{nd}f}±{v[1]*s:.{nd}f}"
rows = []
keys = [f'PM{r}' for r in (30,31,32,33)] + [f'stripe{r}' for r in (30,31,32,33)] + [f'nematic{r}' for r in (30,31,32,33)] + \
       [f'L{a}{r}_{j}' for r in (30,31,32,33) for a in ('PM','stripe') for j in (0,1)] + [f'Lnematic{r}_{j}' for r in (30,31,32,33) for j in (0,1)]
print('| state | E (uHa/e) | local contrast (pp) | bin | hex6 conn | axis AA | one RA | both RR |  (x1e-6)')
for k in keys:
    fn = f'{D}/d_{k}.json'
    if not os.path.exists(fn): continue
    d = json.load(open(fn))
    for (lo, hi), b in zip(d['edges'], d['bins']):
        lab = f'{lo:g}-{hi:g}' if hi < 1e6 else f'>{lo:g}'
        print(f"| {k} | {f(d['E'],1,2)} | {f(d['local']['gap'],100)} | {lab} | {f(b['hex'],1e6,0)} | {f(b['axis'],1e6,0)} | {f(b['one'],1e6,0)} | {f(b['both'],1e6,0)} |")
