"""Predict compression losses before the larger sweeps, using only D=60,120 logs."""
import csv
import math
from pathlib import Path

def model(row, power=None):
    n = int(row["N"])
    gain = 1e6 * (float(row["lo60_total"])-float(row["lo120_total"]))/n
    if power is None:
        power = math.log2(float(row["dw60"])/float(row["dw120"]))
    if power <= 0 or gain <= 0:
        raise ValueError("Require decreasing energy and discarded weight")
    def excess(d):
        return gain*(60/d)**power/(1-2**(-power))
    return power, excess

if __name__ == '__main__':
    with Path(__file__).with_name('precursors.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert [int(x['pr']) for x in rows] == list(range(391,399))
    print("pr,p,actual,predicted,fixed_p3,fixed_p4")
    errors=[]
    for x in rows:
        obs = 1e6 * (float(x['cut_total'])-float(x['ref_total']))/int(x['N'])
        vals = []
        for fixed in (None,3,4):
            p,e = model(x,fixed)
            vals.append(e(int(x['cut_D']))-e(int(x['ref_D'])))
        print(x['pr'], *(f"{v:.6f}" for v in (model(x)[0], obs, *vals)),sep=",")
        errors.append([abs(v-obs) for v in vals])
    for col in zip(*errors):
        print("MAE, max",round(sum(col)/len(col),6),round(max(col),6))
    target = next(x for x in rows if x['pr']=='395')
    p,e = model(target)
    for d in [121,132,144,160,180,200,240]:
        gain = e(121)-e(d)
        print(d,"gain vs K121 (microHa/atom)",round(gain,6),
              "predicted Ha/atom",round(float(target['ref_total'])/102-gain/1e6,10))
