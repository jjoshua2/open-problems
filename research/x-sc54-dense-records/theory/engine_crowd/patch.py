p='vmc.hpp'; s=open(p).read()
old='        for (D& x : k.r) x = g.L * u(R[t]);'
new='''        { const char* ce = getenv("CROWD"); double cs = ce ? atof(ce) : 0;
          if (cs > 0) { double cc[3]; for (int b = 0; b < 3; b++) cc[b] = g.L * u(R[t]);
            for (size_t e = 0; e < k.r.size(); e++) { double z = cc[e % 3] + cs * g.L * (u(R[t]) - .5); k.r[e] = z - g.L * std::floor(z / g.L); } }
          else for (D& x : k.r) x = g.L * u(R[t]); }'''
assert s.count(old)==1
s=s.replace(old,new)
if '#include <cstdlib>' not in s: s=s.replace('#include <chrono>','#include <chrono>\n#include <cstdlib>')
open(p,'w').write(s)
print('patched')
