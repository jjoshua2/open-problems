"""O-04 summary: stripe vs PM energies (64e, 128e, pinned and translation-projected), spin-mode curvatures, decay summary."""
import json
from pathlib import Path
import numpy as np
out = Path('o04/data')
def E(k):
    return json.loads((out / (k + '.json')).read_text())['history'][-1]['stats']
proj = json.loads((out / 'projection.json').read_text())
spin = json.loads((out / 'spinmodes.json').read_text())
hyp = lambda a, b: float(np.hypot(a, b))
L = []
L.append('## Energies (uHa/e). diff = stripe - PM; negative means the stripe is lower.')
L.append('')
L.append('| rs | PM 64e | stripe 64e pinned | stripe - PM pinned | stripe 64e projected | projected - PM | projection gain |')
L.append('|---|---:|---:|---:|---:|---:|---:|')
for r in (30, 31, 32, 33):
    pm = E(f'PM{r}')['E']; st = E(f'stripe{r}')['E']; pj = proj[f'stripe{r}']
    L.append(f"| {r} | {pm[0]:.2f} ± {pm[1]:.2f} | {st[0]:.2f} ± {st[1]:.2f} | {st[0]-pm[0]:+.2f} ± {hyp(st[1],pm[1]):.2f} | {pj['Eproj'][0]:.2f} ± {pj['Eproj'][1]:.2f} | {pj['Eproj'][0]-pm[0]:+.2f} ± {hyp(pj['Eproj'][1],pm[1]):.2f} | {pj['gain'][0]:.2f} ± {pj['gain'][1]:.2f} |")
L.append('')
L.append('| rs | twist | PM 128e | stripe 128e pinned | stripe - PM pinned | stripe projected | projected - PM | projection gain |')
L.append('|---|---|---:|---:|---:|---:|---:|---:|')
avg = {}
for r in (30, 31, 32, 33):
    ds = []; dps = []
    for j in (0, 1):
        pm = E(f'LPM{r}_{j}')['E']; st = E(f'Lstripe{r}_{j}')['E']
        pj = proj.get(f'Lstripe{r}_{j}')
        row = f"| {r} | {j} | {pm[0]:.2f} ± {pm[1]:.2f} | {st[0]:.2f} ± {st[1]:.2f} | {st[0]-pm[0]:+.2f} ± {hyp(st[1],pm[1]):.2f} |"
        ds.append((st[0]-pm[0], hyp(st[1], pm[1])))
        if pj:
            row += f" {pj['Eproj'][0]:.2f} ± {pj['Eproj'][1]:.2f} | {pj['Eproj'][0]-pm[0]:+.2f} ± {hyp(pj['Eproj'][1],pm[1]):.2f} | {pj['gain'][0]:.2f} ± {pj['gain'][1]:.2f} |"
            dps.append((pj['Eproj'][0]-pm[0], hyp(pj['Eproj'][1], pm[1]), pj['Eproj'][0], pj['Eproj'][1], pm[0], pm[1]))
        else:
            row += ' pending | pending | pending |'
        L.append(row)
    avg[r] = (ds, dps)
L.append('')
L.append('Twist-averaged 128e differences (mean of twists; error = sqrt(sum se^2)/2):')
for r, (ds, dps) in avg.items():
    s = f"- rs {r}: pinned stripe - PM {np.mean([d[0] for d in ds]):+.2f} ± {np.sqrt(sum(d[1]**2 for d in ds))/2:.2f}"
    if len(dps) == 2:
        s += f"; projected stripe - PM {np.mean([d[0] for d in dps]):+.2f} ± {np.sqrt(sum(d[1]**2 for d in dps))/2:.2f}"
        s += f"; twist spread PM {abs(dps[0][4]-dps[1][4]):.2f}, projected stripe {abs(dps[0][2]-dps[1][2]):.2f}"
    L.append(s)
L.append('')
L.append('## Low-q spin-mode constraint curvature kappa = d^2E/d<A>^2 at lambda=0 (A = |rho_s(g)|^2/N^2 divided by its std), uHa/e per unit^2')
L.append('')
L.append('| state | mode 0 | mode 1 | mode 2 | mode 3 |')
L.append('|---|---:|---:|---:|---:|')
for k, v in spin.items():
    L.append(f"| {k} modes {' '.join(str(m) for m in v['modes'])} (q rs = {', '.join(f'{x:.2f}' for x in v['qrs'])}) | " + ' | '.join(f"{v['rows'][str(i)]['curvature'][0]:.2f} ± {v['rows'][str(i)]['curvature'][1]:.2f}" for i in range(4)) + ' |')
L.append('')
L.append('| state | slope dE/d<A> : ' + ' | '.join(f'mode {i}' for i in range(4)) + ' |')
L.append('|---|---:|---:|---:|---:|')
for k, v in spin.items():
    L.append(f"| {k} | " + ' | '.join(f"{v['rows'][str(i)]['slope_dEdA'][0]:.2f} ± {v['rows'][str(i)]['slope_dEdA'][1]:.2f}" for i in range(4)) + ' |')
dj = out / 'decay.json'
if dj.exists():
    dec = json.loads(dj.read_text())
    L.append('')
    L.append('## Disjoint-bond profiles (per pair, units 1e-9), tail = midpoint separation R >= 6 (rs=1 units)')
    L.append('')
    L.append('| state | N*sum raw | N*sum connected | raw tail per pair | connected tail per pair | connected |g| weight fraction in tail |')
    L.append('|---|---:|---:|---:|---:|---:|')
    for k, v in dec.items():
        c = f"{v['N_sum_conn'][0]:.3f} ± {v['N_sum_conn'][1]:.3f}" if 'N_sum_conn' in v else 'n/a'
        ct = f"{v['conn_tail_mean_per_pair'][0]*1e9:.2f} ± {v['conn_tail_mean_per_pair'][1]*1e9:.2f}" if 'conn_tail_mean_per_pair' in v else 'n/a'
        cf = f"{v['conn_abs_weight_frac_tail'][0]:.3f} ± {v['conn_abs_weight_frac_tail'][1]:.3f}" if 'conn_abs_weight_frac_tail' in v else 'n/a'
        L.append(f"| {k} | {v['N_sum_raw'][0]:.3f} ± {v['N_sum_raw'][1]:.3f} | {c} | {v['raw_tail_mean_per_pair'][0]*1e9:.2f} ± {v['raw_tail_mean_per_pair'][1]*1e9:.2f} | {ct} | {cf} |")
txt = '\n'.join(L) + '\n'
(out / 'summary.md').write_text(txt)
print(txt)
