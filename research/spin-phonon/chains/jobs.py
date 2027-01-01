from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import check_output
import sys
jobs=[(cell,k) for cell in ('8P','12P','16P','20P','20O','24P','10O') for k in range(int(cell[:-1])//2+1) if cell!='10O' or k==5]
def solve(x):
 c,k=x
 r=check_output(['./generate',c,str(k)],text=True)
 print(r.strip(),flush=True)
 return r
with ThreadPoolExecutor(3) as pool:
 vals=list(pool.map(solve,jobs))
Path('runs.txt').write_text('cell down orbits steps alpha lower80 upper80\n'+''.join(vals))
