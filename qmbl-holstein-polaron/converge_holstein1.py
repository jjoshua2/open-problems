# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
# Apache-2.0. Convergence driver: runs holstein1.py with growing --gen until two successive energies agree to 1e-12.
import json, subprocess, sys, os
inst = json.load(open(sys.argv[1]))   # list of [instance_id, N, w, g]
os.makedirs('logs', exist_ok=True)
for iid, N, w, g in inst:
    tag = iid.replace('/', '_')
    hist = []
    for gen in list(range(4, 200, 1)):
        out = subprocess.run([sys.executable, 'holstein1.py', '--N', str(N), '--w', repr(w), '--g', repr(g), '--gen', str(gen)],
                             capture_output=True, text=True)
        line = [l for l in out.stdout.splitlines() if l.startswith('RESULT')]
        if not line:
            print(iid, 'gen', gen, 'FAILED', out.stderr[-300:], flush=True); break
        d = json.loads(line[0][7:]); hist.append(d)
        with open(f'logs/{tag}.log', 'a') as fh: fh.write(line[0] + '\n')
        print(iid, gen, d['basis'], repr(d['E_total']), flush=True)
        if len(hist) >= 3 and abs(hist[-1]['E_total'] - hist[-2]['E_total']) < 1e-12 and abs(hist[-2]['E_total'] - hist[-3]['E_total']) < 1e-11:
            break
        if len(hist) >= 2 and d['basis'] * d['basis'] / hist[-2]['basis'] > 3_000_000: break
    json.dump(hist[-1], open(f'logs/{tag}.json', 'w'), indent=1)
