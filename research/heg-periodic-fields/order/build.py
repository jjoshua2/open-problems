from pathlib import Path
s=Path('modes/dress.cpp').read_text().replace('NP=23','NP=27')
s=s.replace('  c=trial;','  c=trial;\n#include "order/quad.h"')
assert s.count('quad.h')==1
Path('order/quad.cpp').write_text(s)
