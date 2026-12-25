"""Entries whose claimed energy lies below the exact or estimated exact one. Such an energy is a mistake, not a record.

usage: below_exact.py clone targets.csv out.csv [sigmas=3]
  clone: a clone that holds all branches with entry folders, for example made with
         git init clone; cd clone; git fetch --depth 1 <fork> '+refs/heads/*:refs/remotes/origin/*'
Reads every submissions/**/metadata.yaml on every remote branch, writes one row per entry and prints those that lie too low. Targets from a size formula
have errors of their own: a target marked "exact" decides, the others only say where to look (then run kink.py on the state)."""
import csv
import re
import subprocess
import sys

clone, targets, out, limit = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 3.


def git(*a, **k):
    return subprocess.run(['git', '-C', clone, *a], capture_output=True, **k).stdout


target, files, texts = {r['instance_id']: r for r in csv.DictReader(open(targets))}, {}, {}
for line in git('for-each-ref', '--format=%(objectname) %(refname:strip=3)', 'refs/remotes').decode().splitlines():
    commit, branch = line.split(' ', 1)
    for entry in git('ls-tree', '-r', commit, 'submissions/').decode().splitlines():
        meta, path = entry.split('\t')
        if path.endswith('metadata.yaml'):
            files.setdefault((path, meta.split()[2]), branch)
raw, at = git('cat-file', '--batch', input='\n'.join(sorted({b for _, b in files})).encode() + b'\n'), 0
while at < len(raw):
    end = raw.index(b'\n', at)
    name, _, size = raw[at:end].split()
    texts[name.decode()], at = raw[end + 1:end + 1 + int(size)].decode(errors='replace'), end + 2 + int(size)
rows = []
for (path, blob), branch in files.items():
    get = lambda key: (re.search(rf'^{key}:\s*"?([^"\n]+)', texts[blob], re.M) or [0, ''])[1].strip()
    try:
        energy, sigma = float(get('energy_per_site')), float(get('sigma_per_site') or 0)
    except ValueError:
        continue
    t = target.get(get('instance'), {})
    row = dict(instance=get('instance'), entry=path.split('/')[-2], energy=energy, sigma=sigma, model=get('ai_model'), branch=branch, target=t.get('target', ''), rule=t.get('rule', ''))
    if t.get('target'):
        blur = float(t['target_sigma'] or 0)
        row.update(below=float(t['target']) - energy, sigmas=(float(t['target']) - energy) / max((sigma**2 + blur**2)**.5, 1e-12))
    rows.append(row)
with open(out, 'w', newline='') as f:
    w = csv.DictWriter(f, 'instance entry energy sigma model branch target rule below sigmas'.split())
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: -r.get('sigmas', 0)))
low = sorted((r for r in rows if r.get('sigmas', 0) > limit), key=lambda r: -r['sigmas'])
print(f'{len(rows)} entries, {len(low)} more than {limit:g} sigma below the target')
for r in low:
    print(f"{r['instance']:44s} {r['energy']:.7f}({r['sigma']:.7f}) target {float(r['target']):.7f}, {r['rule']}: below by {r['below']:.7f}, {r['sigmas']:.1f} sigma. {r['model']}, {r['branch']}")
