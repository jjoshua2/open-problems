from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path('/tmp/p36_U4_matched')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read_arm(arm,out):
 a=json.loads((p/arm/'exact.json').read_text());b=json.load(open(out))
 assert a==b
 lo=F(b['main'])-F(b['resX'])-F(b['resZ'])-F(b['psd_loss'])
 assert lo==F(b['lower'])
 r=b['root_floor'];z=b['root_den'];assert r*r<=3*z*z<(r+1)**2
 floor=(lo*10**6).__floor__();assert F(floor,10**6)==F(b['decimal'])
 raw=36*lo;outward=36*F(floor,10**6)
 print(arm,'components',b,'raw total',raw,float(raw),'outward total',outward,float(outward))
 return raw,outward
a,af=read_arm('ctrl','ctrl-exact.json');b,bf=read_arm('transfer','transfer-exact.json')
g=json.loads((p/'gate-receipt.json').read_text())
assert a==F(g['control_raw_total']) and af==F(g['control_floor_total']) and b==F(g['transfer_raw_total']) and bf==F(g['transfer_floor_total'])
old=36*F(json.loads((p/'prior-exact.json').read_text())['decimal'])
assert old==F(g['incumbent'])
assert a<old and af<old and b>old and bf>old
assert bf-old==F(g['transfer_outward_gain'])
assert b<F(g['material_gate']) and bf<F(g['material_gate']) and g['material_pass'] is False
assert b-a==F(g['relative_raw_gain']) and b-a>=F(g['relative_gate']) and g['relative_pass'] is True
print('incumbent',old,'control NONWIN',af,'transfer secondary gain',bf-old,'material gate NONWIN',F(g['material_gate'])-b,'incremental raw PASS',b-a,float(b-a))
seed=sha(p/'prior-U4.npz')
assert seed=='94429750fb7896a0977cd8399d448764c56d92cd904612b3e933c38d7845b9a1'
for arm,q,shape in [('ctrl','aa03d6affb2d14d042f9470ffe1fbc8400b18df7456d6f94b7e4d06be2554742',[74,74,32,32]),('transfer','e68ebbaa6f118932b00477e9fa1a51786ef2261dd33fc6e6f46107cc3d00f290',[114,114,54,54])]:
 s=json.loads((p/arm/'solve-receipt.json').read_text())
 assert s['iterations']==2000 and s['certificate_stop']==48 and s['source_seed_sha']==seed and s['candidate_sha']==sha(p/arm/'candidate.npz')==q and s['no']==shape
 print(arm,'fixed settings same prior seed, 2000 updates/k48, sole candidate SHA verified')
