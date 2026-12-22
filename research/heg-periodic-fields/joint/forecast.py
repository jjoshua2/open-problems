"""Single-observable transfer. Use the 64-electron imaginary component at rs=32 only."""
from summarize import *
p=get('field')
f=p['free2'][1];k=np.array(p['F32']['spin2']['AApooled'])/[f,abs(f)]
def run():
    d0=combine('twist');out=dict(factor=k.tolist(),states={})
    for name,v in d0.items():
        obs=np.array([v['spinRe'],v['spinIm']]);free=np.array(v['free'])
        pred=free*k[0];err=np.hypot(obs[:,1],free*k[1]);z=(obs[:,0]-pred)/err
        out['states'][name]=dict(pred=pred.tolist(),measurement=obs.tolist(),componentZ=z.tolist())
    (d/'forecast.json').write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__':run()
