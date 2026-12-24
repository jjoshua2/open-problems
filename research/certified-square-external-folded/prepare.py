"""Prepare the pinned, publicly sourced #277352 lower-witness module locally.
Source is external and not redistributed as part of our audit package.
"""
import sys,hashlib
from pathlib import Path
p=Path(sys.argv[1]);raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=='d1acd27e5cbeb1502f43b552e9cb31962fca98512b2f7eca137abe3b2169f38b';s=raw.decode();i=s.index('\nSOS = ');j=s.index('\n)',i)+2
code=s[:s.index('Q = 1 << 60')]+s[s.index('def polynomials'):s.index('def enclosure')]+s[i:j]+'\n';compile(code,'external_lower_tmp.py','exec');Path('external_lower_tmp.py').write_text(code)
print('Pinned public external #277352 lower module prepared (local only).')
