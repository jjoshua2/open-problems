"""Blind proposal transport normalization only; no author numerical outcomes."""
import json,hashlib
from pathlib import Path
b=json.load(open('proposal-raw/BASIS.json'));q=json.load(open('proposal-raw/LQ.json'))
assert b['source_blob']=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
assert q['basis_sha256']==hashlib.sha256(Path('proposal-raw/BASIS.json').read_bytes()).hexdigest()
assert q['scale_L']==10**9 and q['scale_q']==10**12
assert len(b['blocks'])==len(q['blocks'])==32
out=[]
for p,v in zip(b['blocks'],q['blocks']):
    assert (p['N'],p['k'])==(v['N'],v['k'])
    assert type(v['L_num']) is int and type(v['L_den']) is int and v['L_den']==10**9 and type(v['q_scale']) is int and v['q_scale']==10**12
    assert type(v['pivot']) is int and 0<=v['pivot']<len(v['q']) and v['q'][v['pivot']]==[10**12,0]
    assert all(type(k) is int for k in p['reps']+p['G'])
    assert all(type(z) is list and len(z)==2 and all(type(x) is int for x in z) for z in v['q'])
    out.append(dict(N=p['N'],k=p['k'],reps=p['reps'],gram=p['G'],lower_numerator=v['L_num'],q=v['q']))
t=Path('PROPOSAL-ONLY.json.new');t.write_text(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n');t.replace('PROPOSAL-ONLY.json')
