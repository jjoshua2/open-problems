"""exact.csv: open problems whose exact energy is known, with the method and the best energy so far."""
import csv
DOTS={'0.01':0.0738350407763682,'0.015625':0.1034066993198593,'0.0277778':0.1606730834928845,'0.1':0.4407918880140720,'0.166667':2/3,'0.25':0.9301405798288994,'0.28':1.0216440136005173}   # dots/two_electron_dots.py, total Ha
UNIT={'QDot2D':'Ha, total','Impurity':'Ha, total','Heisenberg':'J per site, S.S','TFIsing':'per site, Pauli matrices','HEG3D':'Ha per electron'}
SIM={r['instance_id']:(r['energy_per_site'],r['sigma']) for r in csv.DictReader(open('sse/results.csv'))}|{r['instance_id']:(r['energy'],r['sigma']) for r in csv.DictReader(open('gas3d/exact.csv'))}
P=[r['instance_id'] for r in csv.DictReader(open('data/progress.csv'))]; out=[]
for r in csv.DictReader(open('data/targets.csv')):
    f=r['instance_id'].split('/')[0]
    if r['rule'] in('exact','converged tensor network') and f!='QDot2D':
        e,s=SIM[r['instance_id']] if 'simulation without' in r['note'] or f=='HEG3D' else (r['target'],r['target_sigma'])   # our own value itself, with its error; the target never lies above the best state
        out.append((r['instance_id'],e,s,UNIT[f],r['note'],r['best_energy'],r['held_by']))
import json
best={}
for i in json.load(open('data/qmbl.json'))['instances']:
    e=[x['energy'] for x in i['rows'] if x['bound_type']=='variational' and not x.get('defect')]
    if e and i['instance_id'].startswith('QDot2D/harmonic_2_'): best[i['instance_id']]=min(e)
for w,E in DOTS.items():
    for i in P:
        if i.startswith('QDot2D/harmonic_2_O_1_1_w') and abs(float(i.split('_w')[1])-float(w))<1e-4: out.append((i,'%.12f'%E,'1e-10',UNIT['QDot2D'],'two electrons, solved by two methods that agree',best.get(i,''),'listed'))
with open('data/exact.csv','w',newline='') as g:
    w=csv.writer(g); w.writerow(['instance_id','exact_energy','uncertainty','unit','how','best_variational_energy','held_by']); w.writerows(sorted(out))
print(len(out),'solved open problems')
