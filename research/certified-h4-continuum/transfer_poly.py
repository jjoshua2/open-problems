import concurrent.futures as cf, json
from fractions import Fraction as F
from poly_tight import evaluate as primary
from poly_tight_alt import evaluate as alternate
def run(rx):
 r0=json.load(open('poly_tight_2.4_2.4_2_ball.json'));cs=[F(x) for x in r0['coefficients']]
 a=primary(rx,'2.4',F(2),cs,'ball',4,.0005)
 b=alternate(rx,'2.4',F(2),cs,'ball',4,.0005)
 out=dict(rx=rx,ry='2.4',method='square-transferred, no refit',primary=a,alternate=b)
 json.dump(out,open(f'transfer_poly_{rx}.json','w'),indent=2)
 print(rx,a['lower'],b['lower'],flush=True);return out
with cf.ProcessPoolExecutor(max_workers=2) as ex:
 for x in ex.map(run,['1.8','2.188','2.646','3']):pass
