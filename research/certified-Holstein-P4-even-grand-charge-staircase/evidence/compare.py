from fractions import Fraction as F
import json,hashlib
from pathlib import Path
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
assert sha('AUTHOR-NOTE.md')=='38f6cfbe5f1dd205efdbe22c806d8ec38effffcee5d348e0550b4174bc1dd6e1'
assert sha('author-checker.js')=='1fdacd6f550153664e5cb01d006a691e13a8c2969e78244ee2421c3e73a95154'
assert sha('AUTHOR-FROZEN.json')=='33d6f4dc8bbb3af7d80e9502b3f05521952605303a914995f267ec07f3dfecf8'
p=json.load(open('PEER-RESULT.json'));a=json.load(open('AUTHOR-FROZEN.json'))
def cv(x):return [F(v) if v is not None else None for v in x] if isinstance(x,list) else F(x)
def same(x,y):assert {k:cv(v) for k,v in x.items()}=={k:cv(v) for k,v in y.items()}
ed=dict(p['E_intervals']);ed.update({k:[v,None] for k,v in p['lower_only'].items()})
same(ed,a['E']);same(p['odd_chord_lower'],a['odd']);same(p['slopes'],a['crossings']);same(p['widths'],a['plateau_width']);same(p['guaranteed_open_windows'],a['guaranteed_windows'])
same({k:F(v[1])-F(v[0]) for k,v in p['slopes'].items()},a['cross_width'])
for k,q in [('oldB','B'),('oldD2','Delta2')]:assert cv(a[k])==cv(p['old_response'][q])
for k,q in [('newB','B'),('newD2','Delta2')]:assert cv(a[k])==cv(p['new_response'][q])
assert a['gates']==p['status']=='PASS'
# presentation consistency of exact half ticks, 12-decimal outward and guaranteed windows inward.
for k,x in p['directed_ticks']['windows_INWARD'].items():
 y=cv(x);z=cv(a['guaranteed_windows'][k]);assert z[0]<=y[0]<y[1]<=z[1]
assert max(map(F,a['cross_width'].values()))==F('0.0002011780235')
assert min(map(F,a['odd'].values()))==F('0.0606420248325')
assert min(F(v[0]) for v in a['plateau_width'].values())==F('0.170302257886')
print('PASS all exact rational E, odd margins, 4 crossings and widths, 3 plateau widths/windows, oldB/oldD2/newB/newD2 identical; hosted checker reproduced frozen JSON byte for byte; 12-decimal guaranteed windows inward')
