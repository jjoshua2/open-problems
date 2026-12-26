"""Pack the numeric outputs into one no-pickle archive. Regenerate after running all jobs."""
import numpy as np
from pathlib import Path
def main():
    out={}
    for ly in [16,32]:
        for seed in [701,735,791]:
            name=f'{ly}_{seed}'
            for suffix in ['', '_edge','_x']:
                with np.load(name+suffix+'.npz',allow_pickle=False) as z:
                    for k in z.files:
                        out[name+suffix+'_'+k]=z[k]
            if seed==701:
                for g in [0,1]:
                    for s in [1,-1]:
                        z=np.load(f'{name}_v{g}_{s}_8.npz')
                        assert float(z['eps'])==.05
                        out[f'{name}_v{g}_{s}']=z['o'][...,:2]
            else:
                with np.load(name+'_shell.npz') as z:
                    for k in z.files: out[name+'_shell_'+k]=z[k]
    np.savez_compressed('runs.npz',**out)
    print('runs.npz bytes',Path('runs.npz').stat().st_size)
if __name__=='__main__':main()
