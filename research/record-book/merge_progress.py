"""Put the energies of newer.csv (states on the hub that its progress table does not hold yet) into the progress table."""
import csv
SOURCE, NEWER, OUT = 'data/progress_hub.csv', 'newer.csv', 'data/progress.csv'
rows = list(csv.DictReader(open(SOURCE)))
by_id = {r['instance_id']: r for r in rows}
for new in csv.DictReader(open(NEWER)):
    r = by_id[new['instance_id']]
    old = float(r['our_energy']) if r['our_energy'] else None
    # a lower state, or a much sharper measurement of the same one
    if old is None or float(new['energy']) < old or float(new['sigma'] or 'inf') < 0.1 * float(r['our_sigma'] or 0):
        r['our_energy'], r['our_sigma'], r['source'] = new['energy'], new['sigma'], new['source']
        if r['stage'] == 'untouched':
            r['stage'] = 'progress'
with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, rows[0].keys())
    w.writeheader()
    w.writerows(rows)
