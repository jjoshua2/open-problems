"""Get the exact public solver, frozen states and sign checks from Git objects."""
import subprocess as sp, pathlib as pl, hashlib, json
previous="645d369c94a317e85774b6e973e240697d4b416e"
sources={
  "mix.cpp": {
    "ref": "f6b0b5d874c2d1c7f3eb075d57172647de68944b",
    "path": "research/x-j1j2-sq196-frust/transfer/mix.cpp",
    "sha": "c77336712cba5a576b2d29817a2a75f462595db8"
  },
  "fused.hpp": {
    "ref": "f6b0b5d874c2d1c7f3eb075d57172647de68944b",
    "path": "research/x-j1j2-sq196-frust/transfer/fused.hpp",
    "sha": "e93dc4847edd144589d8f43e5a161bc02674d394"
  },
  "node.hpp": {
    "ref": "f6b0b5d874c2d1c7f3eb075d57172647de68944b",
    "path": "research/x-j1j2-sq196-frust/transfer/node.hpp",
    "sha": "b4a79c185c8890e37cd499dfbed25018d0fe87b6"
  },
  "pair.cpp": {
    "ref": "f6b0b5d874c2d1c7f3eb075d57172647de68944b",
    "path": "research/x-j1j2-sq196-frust/code/pair.cpp",
    "sha": "97f9fb8367e6ce68842206b00185c3d137d0bd00"
  }
}
states=json.loads('{"64":{"state.dat":"5a5984a582c656d5c9a8dc30c45fbf6483cc84a85dbf0c6496f66595319ceddc","configs.npz":"f2a9d0b8c9b2508132eea61be92d3cc4ed26754da0cb0f0c6111bf9b71880a56"},"96":{"state.dat":"d2e159b33e9873a62d353b71461e9c1b6f3df5d5a31dc433cb92890ea14d3007","configs.npz":"a47359bac3d9403891a1994145d2fe3a6a8f16bb729392e9eafbc4f82c619247"}}')
def get(obj):
    return sp.check_output(['git','show',obj])
for sha in [previous]+sorted(set(v['ref'] for v in sources.values())):
    sp.run(['git','fetch','--no-tags','--filter=blob:none','--depth=1','origin',sha],check=True)
for name,meta in sources.items():
    data=get(meta['ref']+':'+meta['path'])
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==meta['sha']
    pl.Path(name).write_bytes(data)
for n,table in states.items():
    for name,h in table.items():
        data=get(f'{previous}:research/retained-direction-large/candidate{n}/{name}')
        assert hashlib.sha256(data).hexdigest()==h
        pl.Path(n+name).write_bytes(data)
# Keep the proposal and rebuild schedule. Substitute the positive bridge used
# for all arms and defer Hamiltonian images until the timed pass.
s=pl.Path('mix.cpp').read_text()
def replace(a,b):
    global s
    assert s.count(a)==1, a
    s=s.replace(a,b)
replace("double y=direct ? r*f2/F : f2/F/z;", """
    double ratio=std::sqrt((f2*f2+.02*(1+p.R)+.002*v*v)/(F*F+.02*(1+o.R)+.002*V*V));
    double y=direct ? r*ratio : ratio/z;""")
replace("q[4]=local(s,a,nr,h,weight,o,F,V,basis+sample,st);","q[4]=0;")
pl.Path('bridge.cpp').write_text(s)
