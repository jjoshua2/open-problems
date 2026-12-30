from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path('../p36_u6_ext36_ext52_author')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
oldrec=json.loads((p/'prior-exact.json').read_text())
old,oldfloor=36*F(oldrec['lower']),36*F(oldrec['decimal'])
vals={}
for arm,no,nz,neq in [('ctrl',[98,98,38,38],28241,827),('transfer',[114,114,54,54],48000,1107)]:
 a=json.loads((p/arm/'exact.json').read_text()); b=json.load(open(arm+'-exact.json'))
 assert a==b
 lo=F(b['main'])-F(b['resX'])-F(b['resZ'])-F(b['psd_loss']);assert lo==F(b['lower'])
 sq,z=b['root_floor'],b['root_den'];assert sq*sq<=3*z*z<(sq+1)**2
 assert F((lo*10**6).__floor__(),10**6)==F(b['decimal'])
 raw,fl=36*lo,36*F(b['decimal'])
 s=json.loads((p/arm/'solve-receipt.json').read_text())
 assert s['iterations']==2000 and s['certificate_stop']==48 and s['source_seed_sha']==sha(p/'prior-U6.npz')=='a1c2bdd2dd57b22b0fcb3eec37898a43412972b07d5e4b4062b729e314aefa25'
 assert s['candidate_sha']==sha(p/arm/'candidate.npz') and s['no']==no and s['local_nz']==nz and s['neq']==neq and s['global_mx']==1850
 vals[arm]={'raw':str(raw),'floor':str(fl),'raw_display':float(raw),'floor_display':float(fl),'strict_raw_gain':str(raw-old),'strict_raw_gain_display':float(raw-old),'strict_pass':raw>old,'floor_gain':str(fl-oldfloor)}
a,b=F(vals['ctrl']['raw']),F(vals['transfer']['raw'])
vals['comparison']={'incumbent_raw':str(old),'incumbent_floor':str(oldfloor),'absolute_gate':str(F('-24.82')),'absolute_pass':b>=F('-24.82'),'absolute_margin':str(b-F('-24.82')),'raw_gain_relative':str(b-a),'raw_gain_relative_display':float(b-a),'relative_gate':str(F('.018')),'relative_pass':b-a>=F('.018')}
Path('comparison.json').write_text(json.dumps(vals,indent=2)+'\n')
print(json.dumps(vals,indent=2))
