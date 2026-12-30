"""Table of the scored states in states/: python table.py VERIFIER_DIR"""
import glob, json, os, sys
here = os.path.dirname(os.path.abspath(__file__)); rows = []
for f in glob.glob(os.path.join(here, 'states', 'chain_*.json')):
    c = json.load(open(f)); r = os.path.basename(f)[:-5]; i = os.path.join(sys.argv[1], 'instances/Hchain', r + '.json')
    if not os.path.exists(i): continue
    i = json.load(open(i)); N = i['n_sites']; v = min(x['energy'] for x in i['rows'] if x.get('bound_type') == 'variational') / N
    e = c.get('energy_per_site', c.get('e_per_site')); rows.append((N, r.split('_')[-1], float(i['params']['R']), e, v, c))
if rows and rows[0][3] is None: sys.exit(json.dumps(rows[0][5])[:1500])
print('| atoms | basis | R (bohr) | energy per atom | listed variational | lower by (mHa) |\n|---|---|---|---|---|---|')
for N, b, R, e, v, c in sorted(rows, key=lambda x: x[:3]): print(f'| {N} | {b} | {R:g} | {e:.6f} | {v:.6f} | {1e3 * (v - e):.1f} |')
