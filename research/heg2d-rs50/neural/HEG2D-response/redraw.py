# Regenerate the HEG2D-response neural draws (midpoint strength 1/2) from recorded seeds.
import sys,time,hashlib
from pathlib import Path
import numpy as np
from draw import rescale,draw,src
rs=int(sys.argv[1])
start=time.process_time()
seed=2301710+rs*100
y,rates=draw(rescale(rs),seed,.5,24,120,2600,24)
assert np.isfinite(y).all()
Path('draws').mkdir(exist_ok=True)
np.savez(f'draws/n{rs}.npz',y=y,rates=rates,seed=seed,sha=hashlib.sha256(src.read_bytes()).hexdigest())
print(rs,seed,rates.mean(0),y[:,:,54].max(),time.process_time()-start,flush=True)
