"""Build the positive SJB amplitude alone, avoiding singular old-node subtraction."""
from pathlib import Path
s=Path('return/large.cpp').read_text()
s=s[:s.index(' for(int off:{0,u})')]+s[s.index(' if(spec){\n double a=spec[0]'):]
Path('nodes/amp.cpp').write_text(s)
