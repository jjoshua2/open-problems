
s=open('train4.py').read()
s=s.replace('for al in sorted(LSCALES, reverse=True):','for al in ls_scales:')
s=s.replace('    best = (0.0, E0, 1.0); trials = []\n','    best = (0.0, E0, 1.0); trials = []\n    ls_scales = sorted(set(LSCALES) | set(LSCALES_SMALL), reverse=True) if EXTEND else sorted(LSCALES, reverse=True)\n',1)
s=s.replace('CUT = float(','EXTEND = os.environ.get("EXTEND", "1") == "1"; LSCALES_SMALL = [float(v) for v in os.environ.get("LSCALES_SMALL", "0.125 0.0625 0.03 0.015 0.007").split()]\nCUT = float(',1)
open('train4.py','w').write(s)
print('ok')
