"""Frozen half step. Sample a positive density covering excursions of the quadratic basis."""
from pathlib import Path
s=Path('bridge.cpp').read_text()
s=s.replace('f2*f2+eta*(1.+p.R)','f2*f2+eta*(1.+p.R)+.002*v*v').replace('F*F+eta*(1.+o.R)','F*F+eta*(1.+o.R)+.002*V*V')
Path('half.cpp').write_text(s)
s=Path('bridge.py').read_text().replace("'bridge.so'","'half.so'").replace("    assert coef.size==15","    assert coef.size==15\n    coef *= .5\n    coef[0] += .5")
s=s.replace('    Z=F**2+args.eta*(1+o[...,1])','    Z=F**2+args.eta*(1+o[...,1])+.002*V**2')
Path('half.py').write_text(s)
