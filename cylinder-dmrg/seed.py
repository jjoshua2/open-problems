"""Take over a Q-19 state: seed.py L J2 -> s{L}_{J2}/"""
import sys, os, json, numpy as np, subprocess, shutil
L, j = int(sys.argv[1]), sys.argv[2]; o = f's{L}_{j}'; src = f'/mnt/project-files/q19/{L}x{L}_{j}'; shutil.rmtree(o, ignore_errors=True); os.makedirs(o+'/ck')
if os.path.exists(src+'/ck.tar'): subprocess.run(['tar', 'xf', src+'/ck.tar', '-C', o+'/ck'], check=True)
else: subprocess.run(f'cp {src}/ck/* {o}/ck/', shell=True, check=True)
d = o+'/ck'
if os.path.isdir(d+'/ck'): subprocess.run(f'mv {d}/ck/* {d}/; rmdir {d}/ck', shell=True)
s = json.load(open(src+'/state.json')); l = s['log'][-1]; N = L*L; E = l[2]*N*4
json.dump({'log': [[l[0], False, E, E/N, l[3], l[4]]]}, open(o+'/state.json', 'w'))
np.save(o+'/order.npy', np.array([(k//L)*L+(k % L if (k//L) % 2 == 0 else L-1-k % L) for k in range(N)])); os.makedirs(o+'/scr', exist_ok=True); print(o, l)
