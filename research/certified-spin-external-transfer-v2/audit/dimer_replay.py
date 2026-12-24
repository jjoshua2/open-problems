"""Reproduce only the lower PSD witness in pinned external #324850."""
from pathlib import Path
import hashlib,runpy,time,sys
from fractions import Fraction as F
p=Path(sys.argv[1]);raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=='5e8f97dc530bf08b34f7b5c98c5bfe747a0e0e3501365330181b5db166d04437'
s=runpy.run_path(str(p),run_name='pinned_dimer_audit');start=time.monotonic();s['geometry']();s['lower'](F('0.65227935'),s['SHIFT']);print('LOCAL DIMER PSD PASSED',F('0.65227935'),'elapsed',time.monotonic()-start,flush=True)
