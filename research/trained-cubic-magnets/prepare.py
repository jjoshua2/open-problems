"""Get the exact public solver, frozen states and sign checks from Git objects."""
import sys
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
offline=sys.argv[1:]==['--offline']
if not offline:
    for sha in [previous]+sorted(set(v['ref'] for v in sources.values())):
        sp.run(['git','fetch','--no-tags','--filter=blob:none','--depth=1','origin',sha],check=True)
for name,meta in sources.items():
    data=(pl.Path("original")/name).read_bytes() if offline else get(meta['ref']+':'+meta['path'])
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==meta['sha']
    pl.Path(name).write_bytes(data)
if not offline:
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
# Make the already computed H^2 contractions available to the cubic host.
# This is separate from the timing experiment in spin.so.
s=pl.Path('fused.hpp').read_text()
replace('static Obs2 evaluate_all(const State &s) {','static Obs2 evaluate_all(const State &s, double *transport=nullptr) {')
replace('o.W-=.5*J*(.5*D+p[s.slot[i]]*diag);','''o.W-=.5*J*(.5*D+p[s.slot[i]]*diag);
        if(transport) {
            int v=s.slot[i];
            const double *x=s.blk(j), *y=x+N;
            double t0=0,t1=0,t2=0,t3=0,z=0;
            // (M Y)_ji, (P Y2)_ji. Y=sum g adj(M_kl) M_k*.
            #pragma omp simd reduction(+:t0,t1,t2,t3)
            for(int k=0;k<N;k++) {
                const double *q=w.Y.data()+k*N+2*v;
                t0+=x[k]*q[0]; t1+=x[k]*q[1];
                t2+=y[k]*q[0]; t3+=y[k]*q[1];
            }
            #pragma omp simd reduction(+:z)
            for(int k=0;k<n;k++) z+=p[k]*w.Y2[k*n+v];
            double tr=y[2*v+1]*t0-x[2*v+1]*t2-y[2*v]*t1+x[2*v]*t3;
            transport[b]=o.E+diag+(.5*D+z-tr)/p[v];
        }''')
pl.Path('transport.hpp').write_text(s)
s=pl.Path('bridge.cpp').read_text()
replace('#include "fused.hpp"', '#ifdef TRANSPORT\n#include "transport.hpp"\n#else\n#include "fused.hpp"\n#endif')
pl.Path('bridge.cpp').write_text(s)
