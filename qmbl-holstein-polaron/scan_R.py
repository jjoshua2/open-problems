# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
# Apache-2.0. R-restricted convergence scan for the strong-coupling single-polaron instances.
# usage: python scan_R.py <instances.json> <R>
import json, subprocess, sys, os
inst = json.load(open(sys.argv[1])); R = int(sys.argv[2])
os.makedirs('logs', exist_ok=True)
for iid, N, w, g in inst:
    tag = iid.replace('/', '_'); prev = None
    for gen in range(20, 400, 5):
        out = subprocess.run([sys.executable, 'holstein1.py', '--N', str(N), '--w', repr(w), '--g', repr(g),
                              '--gen', str(gen), '--R', str(R)], capture_output=True, text=True)
        line = [l for l in out.stdout.splitlines() if l.startswith('RESULT')]
        if not line:
            print(iid, R, gen, 'FAILED', out.stderr[-300:], flush=True); break
        d = json.loads(line[0][7:])
        with open(f'logs/{tag}_R{R}.log', 'a') as fh: fh.write(line[0] + '\n')
        print(iid, R, gen, d['basis'], repr(d['E_total']), round(d['seconds']), flush=True)
        if prev is not None and abs(prev - d['E_total']) < 1e-11: break
        if d['basis'] > 900_000 or d['seconds'] > 400: break
        prev = d['E_total']
