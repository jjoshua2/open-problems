"""Expose only public scorecards, run settings and logs. Never package progress."""
import base64,hashlib,pathlib,sys,shutil,json
dest=pathlib.Path("evidence")
dest.mkdir(exist_ok=True)
d=pathlib.Path(sys.argv[1])
for label in ('plan.json','logpsi.log','first.log','second.log','first.json','second.json',
              'first.diagnostics.json','second.diagnostics.json','entry.json','combine.log','summary.json'):
    f=d/label
    if not f.is_file(): continue
    shutil.copyfile(f,dest/label)
    data=f.read_bytes()
    print('FILE',label,len(data),hashlib.sha256(data).hexdigest())
    if label.endswith('.json') and len(data)<80000 and 'diagnostics' not in label:
        for i in range(0,len(data),2048):
            print('CARD',label,i,base64.b64encode(data[i:i+2048]).decode())
if pathlib.Path('pair.log').is_file(): shutil.copy('pair.log',dest)
