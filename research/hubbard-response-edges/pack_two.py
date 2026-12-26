"""Prepare a two-position 6x32 candidate from the checked public entry files."""
from pathlib import Path
from fetch import fetch,ROOT

def pack():
    fetch()
    out=ROOT/'two-shift'
    out.mkdir(exist_ok=True)
    code=(ROOT/'16'/'host_state.py').read_text()
    old='nb = int(d["stripe_period"])'
    if code.count(old)!=1:raise ValueError('unexpected source')
    code=code.replace(old,'nb = 2').replace('b = 0 .. stripe_period-1','b = 0, 1')
    for name,payload in [('host_state.py',code.encode()),('fast_host.cpp',(ROOT/'16/fast_host.cpp').read_bytes()),
                         ('state.npz',(ROOT/'32/state.npz').read_bytes())]:
        target=out/name
        if target.exists() and target.read_bytes()!=payload:raise FileExistsError(target)
        if not target.exists():target.write_bytes(payload)
    print('Unchanged 32/state.npz. Two adjacent translations. Output in',out)
if __name__=='__main__':pack()
