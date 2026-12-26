"""Pack analytic, energy-free shift sums and verify input hashes."""
from fetch import ROOT,fetch
from pack_grouped import grouped
import hashlib

def make(ly,offsets,weights,output):
    src=ROOT/'grouped-two'
    code=(src/'host_state.py').read_text()
    changes=[('b = 0, 1, T_b','b in '+str(offsets)+', weights '+str(weights)+', T_b'),
             ('nb = 2;',f'nb = {len(offsets)};'),
             ('for b in range(nb):',f'for b, shift in enumerate({offsets}):'),
             ('ly - b:', 'ly - shift:'), (':ly - b]',':ly - shift]'),
             ('(s * np.exp(l -',f'(np.asarray({weights})[:, None] * s * np.exp(l -')]
    for old,new in changes:
        if code.count(old)!=1:raise ValueError(old)
        code=code.replace(old,new)
    dst=ROOT/output
    dst.mkdir(exist_ok=True)
    for name,x in [('host_state.py',code.encode()),('fast_host.cpp',(src/'fast_host.cpp').read_bytes()),
                  ('state.npz',(ROOT/str(ly)/'state.npz').read_bytes())]:
        p=dst/name
        if p.exists() and p.read_bytes()!=x:raise FileExistsError(p)
        if not p.exists():p.write_bytes(x)
        print(output,name,hashlib.sha256(x).hexdigest())
if __name__=='__main__':
    grouped()
    make(32,(0,1,2),(1,2**.5,1),'three32')
    make(16,(0,2,4,6),(1,1,1,1),'even16')
