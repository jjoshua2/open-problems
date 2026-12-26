"""Optional connected-batch optimization for the two-term and single-term 6x32 hosts."""
from pack_two import pack
from fetch import ROOT
import hashlib

BEFORE='''        bool have = false; int osg = 1; for (int64_t r = b[k]; r < b[k + 1]; r++)'''
AFTER='''        bool have = false; int osg = 1;
        // In a block of >=17 distinct nearest-neighbor hops from one parent,
        // at most eight rows touch a given site. Recover each original site
        // value by majority. Require a valid filling and confirm the entire
        // block consists of supported moves. Otherwise use the old fallback.
        if (b[k + 1] - b[k] >= 17) {
          int nu = 0, nd = 0;
          bool ok = true;
          for (int i = 0; i < L; ++i) {
            int votes[4] = {};
            for (int j = 0; j < 17; ++j) {
              const int state = S[(b[k] + j) * L + i];
              if ((unsigned)state >= 4) { ok = false; break; }
              ++votes[state];
            }
            int t = std::max_element(votes, votes + 4) - votes;
            if (!ok || votes[t] < 9) { ok = false; break; }
            par[i] = t;
            nu += up(t);
            nd += dn(t);
          }
          ok = ok && nu + nd == h->p.N && 2 * nu == h->p.N;
          for (int64_t r = b[k]; ok && r < b[k + 1]; ++r) {
            int at[2];
            const int8_t* y = &S[r * L];
            int changes = differ(L, par.data(), y, at, 2);
            ok = changes == 0 || (changes == 2 &&
              movable(par[at[0]], par[at[1]], y[at[0]], y[at[1]]));
          }
          if (ok && fresh(c, par.data())) {
            have = true;
            osg = ordersign(*c);
            ++full;
          }
        }
        for (int64_t r = b[k]; r < b[k + 1]; r++)'''
def grouped():
    pack()
    src=ROOT/'two-shift'
    c=(src/'fast_host.cpp').read_text()
    assert c.count(BEFORE)==1
    update=c.replace(BEFORE,AFTER)
    py=(src/'host_state.py').read_text()
    for label,count in [('grouped-two',2),('grouped-single',1)]:
        dst=ROOT/label
        dst.mkdir(exist_ok=True)
        code=py if count==2 else py.replace('nb = 2;','nb = 1;').replace('b = 0, 1','b = 0')
        for file,data in [('fast_host.cpp',update.encode()),('host_state.py',code.encode()),
                          ('state.npz',(src/'state.npz').read_bytes())]:
            p=dst/file
            if p.exists() and p.read_bytes()!=data: raise FileExistsError(p)
            if not p.exists(): p.write_bytes(data)
            print(p.relative_to(ROOT),hashlib.sha256(data).hexdigest())
if __name__=='__main__': grouped()
