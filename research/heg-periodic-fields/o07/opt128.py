"""O-04 part 1 (128e): independent optimization of PM fluid and stripe crystal at each rs and twist.
Starts from the rs32 competition parameters (stripe: 64e optimized stripe, extensive offsets doubled). Restartable per stage."""
import cell128 as c
from cell128 import *
import os, time, json
from pathlib import Path
from fit128 import fitstep128 as fitstep
CYC = 3
FINAL = [12, 352, 2200, 6]
TRAIN = [10, 160, 900, 5]
out = Path('o07/data'); bankdir = Path('o07/banks'); bankdir.mkdir(parents=True, exist_ok=True); bankdir.mkdir(parents=True, exist_ok=True)

def run(name, r, j):
    key = f'L{name}{r}_{j}'; fn = out / (key + '.json')
    rec = json.loads(fn.read_text()) if fn.exists() else dict(name=name, r=r, twist=j, done=[], history=[])
    m = Cell128(name, r, j)
    seed = 311000000 + 100000 * (r - 30) + 10000 * j + (5000 if name == 'stripe' else 7000 if name == 'nematic' else 0)
    p = np.array(rec['history'][-1]['p_after']) if rec['history'] else m.p.copy()
    def save():
        tmp = fn.with_suffix('.tmp'); tmp.write_text(json.dumps(rec, indent=1, default=lambda u: np.asarray(u).tolist())); os.replace(tmp, fn)
    for k in range(CYC + 1):
        stage = f'train{k}' if k < CYC else 'final'
        if stage in rec['done']: continue
        spec = [seed + 30 * k] + (TRAIN if k < CYC else FINAL)
        t = time.time(); y = m.draw(p, *spec); st = desc(y)
        a = dict(stage=stage, spec=spec, stats=st, p=p.tolist(), seconds=time.time() - t)
        if k < CYC:
            q, info = fitstep(m, p, y[:, ::2]); a['step'] = info; a['p_after'] = q.tolist(); p = q
        else:
            np.save(bankdir / ('raceLN' + f'{r}_{j}' if name == 'nematic' else 'race' + key), y); a['p_after'] = p.tolist()
        rec['history'].append(a); rec['done'].append(stage); save()
        print(key, stage, np.round([*st['E'], st['std'], st['acceptance']], 3), round(time.time() - t), flush=True)

if __name__ == '__main__':
    for arg in sys.argv[1:]:
        key, j = arg.split('_'); name = key.rstrip('0123456789'); r = int(key[len(name):]); run(name, r, int(j))
