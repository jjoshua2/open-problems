"""Check original donor evidence, projected energies and the archived singlets."""
from pathlib import Path
import hashlib
import csv
import json
import numpy as np
from spin_check import evaluate
from transfer import GRID, predict, prepare


def read(p):
    return json.loads(Path(p).read_text())


def audit():
    all_runs = [*GRID,'hex','dimer','ring6repeat']
    all_runs += [key+label for label in ['big','small'] for key in GRID
                 if key.startswith('ring') or key=='chain']
    cpu = 0.
    for run in all_runs:
        v = read(f'raw/{run}.json')
        cpu += v['cpu']
        events = list(map(json.loads,Path(f'raw/{run}.log').read_text().splitlines()))
        assert events[-1]['event']=='checked' and len(events)==6
        S,L,R = prepare(v)
        assert abs(np.array(v['probe_matrix'])-(.69*np.array(v['L'])+.31*np.array(v['R']))).max()<1.e-9
        assert abs(v['source'][0]-L[0,0])<1.e-9 and abs(v['source'][1]-R[1,1])<1.e-9
        assert np.linalg.eigvalsh(S)[0] >= -1.e-9
        if v['job'] not in GRID:
            continue
        grid = GRID[v['job']][1]
        if run.endswith(('big','small')):
            grid = [8.] if v['ne'] else grid
        for t in grid:
            x = predict(v,t)
            # Recover H(t) from a different pair of direct contractions than transfer.py.
            y = (t-v['left'])/(v['probe']-v['left'])
            H = (1-y)*np.array(v['L'])+y*np.array(v['probe_matrix'])
            G = np.array(v['S'])
            w = x['weight']
            vec = np.array([1-w,np.copysign(w,G[0,1])])/np.sqrt(G.diagonal())
            assert abs(vec@H@vec/(vec@G@vec)-x['adaptive']) < 1.e-9
    d = read('raw/dimer.json')
    assert abs(predict(d,8.)['adaptive']-(8.-np.sqrt(80.))/4)<1.e-10
    a = read('raw/ring6.json')
    b = read('raw/ring6repeat.json')
    assert all(a[k]==b[k] for k in ('archive','source','L','R','S','probe_matrix'))
    m = predict(a,.6)
    full = read('raw/check112.json')
    assert abs(full['energy']-m['adaptive']) < 1.e-10
    for k,ij in [('ll',(0,0)),('rr',(1,1)),('lr',(0,1))]:
        norm,j1,j2 = full[k]
        assert abs(norm-np.array(a['S'])[ij]) < 1.e-10
        for side,mat in [('left','L'),('right','R')]:
            assert abs(j1+a[side]*j2-np.array(a[mat])[ij]) < 1.e-10
    for dim in [24,32]:
        p = Path(f'ring6-D{dim}.npz')
        z = evaluate(p,.6,m['weight'])
        assert abs(z['energy']-read(f'raw/compact{dim}.json')['energy']) < 1.e-11
        assert z['energy'] < -.380804138-1.e-7
        print(p,hashlib.sha256(p.read_bytes()).hexdigest(),z['energy'])
    for k,dim in [(4,80),(6,32)]:
        for budget in (112,256):
            run=f'ring{k}n{budget}'
            a=read('raw/'+run+'.json')
            c=read('raw/'+run+'-check.json')
            cpu += a['cpu']+c['cpu']
            assert abs(c['energy']-predict(a,k/10)['adaptive'])<1.e-10
            if budget==256:
                b=read(f'raw/ring{k}small.json')
                assert all(a[field]==b[field] for field in ('archive','source','L','R','S','probe_matrix'))
        stem=f'ring{k}n112-D{dim}'
        c=read('raw/'+stem+'-check.json')
        p=Path(stem+'.npz')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==c['sha256']
        z=evaluate(p,k/10,c['weight'])
        assert abs(z['energy']-c['energy'])<1.e-11
        assert z['energy'] < {4:-.3803882,6:-.380804138}[k]-1.e-7
        print(stem,z['energy'])
    board = list(csv.DictReader(open('comparison.csv')))
    assert len(board)==len({r['instance'] for r in board})==23
    assert sum(bool(r['listed']) for r in board)==15
    # The count includes replays, not additional unique cells.
    assert {x['instance'] for x in board if x['clears']=='1'}=={'J1J2/chain_100_P_0.6'}
    short=list(csv.DictReader(open('comparison-small.csv')))
    for key in ['plain_clears','clears']:
        assert {x['instance'] for x in short if x[key]=='1'}=={'J1J2/chain_100_P_0.4','J1J2/chain_100_P_0.6'}
    print(len(all_runs)+4,'source runs checked, CPU seconds including four narrow contractions',cpu)


if __name__=='__main__':
    audit()
