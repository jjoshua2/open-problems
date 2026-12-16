# SPDX-License-Identifier: Apache-2.0
from forecast import Path,json
import shutil
k='26_P_21_5_15'
if __name__=='__main__':
    old='26_P_13_13_15'
    d=json.loads(Path('instances',old+'.json').read_text())
    d['instance_id']='HEG2D/square_'+k
    d['params'].update(N_up=21,N_dn=5)
    Path('instances',k+'.json').write_text(json.dumps(d,indent=2)+'\n')
    Path('models',k).mkdir(exist_ok=True)
    shutil.copyfile(Path('models',old,'params.npz'),Path('models',k,'params.npz'))
