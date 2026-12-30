"""Only public scorecards and text logs. Exclude sampler checkpoints."""
import json,shutil,sys,hashlib,base64,zlib
from pathlib import Path
d=Path('pair'+sys.argv[1])
out=Path('variance-evidence')
out.mkdir(exist_ok=True)
for p in sorted(d.glob('*')):
    if p.name not in ('plan.json','summary.json','entry.json','first.json','second.json','logpsi.json','first.diagnostics.json','second.diagnostics.json','first.log','second.log','logpsi.log','probe.log','probe.json'):continue
    shutil.copy2(p,out/p.name)
    if p.suffix=='.json':
        data=p.read_bytes()
        print('CARD_HASH',p.name,hashlib.sha256(data).hexdigest())
        packed=base64.b64encode(zlib.compress(data,9)).decode()
        for i in range(0,len(packed),3000):
            print('CARD',p.name,i,packed[i:i+3000])
    else:
        print(p.name,*p.read_text().splitlines()[-12:],sep='\n')
