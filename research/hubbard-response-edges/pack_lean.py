"""Eliminate per-chain rebuild workspace. Keep numerical formula and update order."""
from pathlib import Path
import hashlib,sys

def trim(code):
    # The only callers using the old Fast::w are rebuild and isolated fresh rows.
    # Neither needs any contents after it returns. Allocate on the executing worker.
    for a,b in [
        ('int sg0; W1 w; const double*cc;', '''int sg0;
  W1& scratch() const {
    static thread_local W1 temp;
    temp.init(L,N,KB);
    return temp;
  }
  const double*cc;'''),
        ('tables(); w.init(L,N,KB); Tt.resize','tables(); Tt.resize'),
        ('bool rebuild(){ since=0;', 'bool rebuild(){ W1& w=scratch(); scr.who=nullptr; since=0;'),
        ('at_.data(), c->w, sg, nullptr','at_.data(), c->scratch(), sg, nullptr'),
        ('const int NS = 512;', 'const int NS = 128;'),
        # G is workspace for Rt. The other two square matrices aren't needed.
        ('G.resize(4*L*L);Gt.resize(4*L*L);','G.resize(2*L*N);')
    ]:
        if code.count(a)!=1:raise ValueError(a)
        code=code.replace(a,b)
    return code

def make(path):
    src=Path(path);dst=Path('lean_'+path)
    dst.mkdir(exist_ok=True)
    for file in ('host_state.py','fast_host.cpp','state.npz'):
        data=(src/file).read_bytes()
        if file=='fast_host.cpp':data=trim(data.decode()).encode()
        p=dst/file
        if p.exists() and p.read_bytes()!=data:raise FileExistsError(p)
        p.write_bytes(data)
        print(dst,file,hashlib.sha256(data).hexdigest())
if __name__=='__main__':
    for folder in sys.argv[1:] or ['three32','16','ratio16','ratio32','ratio_single32']:
        make(folder)
