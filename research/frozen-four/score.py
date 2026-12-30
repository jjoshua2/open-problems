"""Offline comparison. Run only after saving the predictions."""
import csv,json,math,pathlib,collections
P=pathlib.Path
def read(name):
    with open(name) as f:return list(csv.DictReader(f))
raw=[json.loads(line) for line in open("predictions.jsonl")]
pred={r['id']:r for r in raw}
assert len(raw)==len(pred)==65
refs=read('targets.csv')
assert len(refs)==65 and {r['instance_id'] for r in refs}==pred.keys()
by=collections.defaultdict(list)
result=[]
for row in refs:
    key=row['instance_id']
    rec=pred[key]
    E=rec['E']
    if 'norm' in rec:
        assert abs(rec['norm']-1)<1e-7 and abs(rec['sourceEnergy']-rec['replay'])<1e-8
    else:
        r=float(key.split('_')[-1])
        assert abs(E-(rec['b']['T']/r**2+rec['b']['V']/r))<1e-9
    gap=float(row['target'])-E
    passed=gap>max(1.e-7,2*float(row['sigma'] or 0))
    new=passed and row['prior']==''
    family=key.split('/')[0]
    by[family].append((passed,new))
    result.append(dict(instance=key,source=rec['source'],estimate=E,listed=row['target'],
        gap=round(gap,12),clears=int(passed),prior=row['prior'],fresh=int(new)))
with open('comparison.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=result[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(result)
for k,items in by.items(): print(k,len(items),sum(p for p,n in items),sum(n for p,n in items))
