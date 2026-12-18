"""Generate a large-cell build of the same base solver. Run in the parent directory."""
from pathlib import Path
import hashlib,json,numpy as np
s=Path('gas.cpp').read_text()
for a,b in [
 ('int M=48','int M=116'),('p[4],f','rc,p[8],f'),('double vol=','rc=params[40]/r;double vol='),
 ('D==3?4:5','D==3?4:13'),('sq(L/2)','sq(rc)'),('pow(L/2,3)','pow(rc,3)'),('b=t-L/2','b=t-rc'),
 ('params+36','params+40'),('6:2);j++','6:3);j++')]:
    assert a in s,a
    s=s.replace(a,b)
# Eight square shell norms are 1,2,4,5,8,9,10,13.
Path('return/large.cpp').write_text(s)
