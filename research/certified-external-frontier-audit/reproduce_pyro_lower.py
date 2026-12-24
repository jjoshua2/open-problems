"""Reproduce lower endpoint only from the exact external source.
Usage: python -I reproduce_pyro_lower.py /path/to/nobody519-run.py
Download the pinned Apache-2.0 original from the README and verify SHA256.
"""
from fractions import Fraction
import hashlib,runpy,sys
from pathlib import Path
p=Path(sys.argv[1]).resolve()
assert hashlib.sha256(p.read_bytes()).hexdigest()=='7f2474119f8ac47c111d056d8a99f92af015ab9b048e49022715d036585f4ae0'
m=runpy.run_path(str(p));lo=m['lower']();assert lo>=Fraction(-5303575149,10**10)
print('exact lower',lo,'decimal',float(lo),'outward bound',Fraction(-5303575149,10**10))
