from pathlib import Path
p=Path('return/native.cpp').read_text()
p=p.replace('  double cost=0;','''  for(int j=0;j<h;j++)v[1+j]*=slope;
#include "melt/local.h"
  double cost=0;''').replace('double t=v[1+j]*slope','double t=v[1+j]')
assert 'melt/local.h' in p
Path('melt/local.cpp').write_text(p)
