"""O-07: optimize the elliptic-occupation ('nematic', orientational order without a lattice) state at 64e, rs 30-33,
with exactly the O-04 budget: 4 training cycles [10,192,1050,5] + final [16,560,2800,6]; same seeds rule as O-04 opt64
(seed = 301000000 + 100000*(r-30) + 1000*families.index(name)). Restartable per stage."""
import env, sys, os, time, json
from pathlib import Path
import numpy as np
from compete import *
CYC = 4
FINAL = [16, 560, 2800, 6]
TRAIN = [10, 192, 1050, 5]
out = Path('o07/data'); bankdir = Path('o07/banks'); bankdir.mkdir(parents=True, exist_ok=True)

def run(name, r):
    key = f'{name}{r}'; fn = out / (key + '.json')
    rec = json.loads(fn.read_text()) if fn.exists() else dict(name=name, r=r, done=[], history=[])
    m = Cell(name, r)
    seed = 301000000 + 100000 * (r - 30) + 1000 * families.index(name)
    p = np.array(rec['history'][-1]['p_after']) if rec['history'] else m.p.copy()
    def save():
        tmp = fn.with_suffix('.tmp'); tmp.write_text(json.dumps(rec, indent=1, default=lambda u: np.asarray(u).tolist())); os.replace(tmp, fn)
    for j in range(CYC + 1):
        stage = f'train{j}' if j < CYC else 'final'
        if stage in rec['done']: continue
        spec = [seed + 30 * j] + (TRAIN if j < CYC else FINAL)
        t = time.time(); y = m.draw(p, *spec); st = desc(y)
        a = dict(stage=stage, spec=spec, stats=st, p=p.tolist(), seconds=time.time() - t)
        if j < CYC:
            q, info = fitstep(m, p, y[:, ::2]); a['step'] = info; a['p_after'] = q.tolist(); p = q
        else:
            np.save(bankdir / ('race' + ('N' if name == 'nematic' else name) + str(r)), y); a['p_after'] = p.tolist()
        rec['history'].append(a); rec['done'].append(stage); save()
        print(key, stage, np.round([*st['E'], st['std'], st['acceptance']], 3), round(time.time() - t), flush=True)

if __name__ == '__main__':
    for arg in sys.argv[1:]:
        name = arg.rstrip('0123456789'); r = int(arg[len(name):]); run(name, r)
