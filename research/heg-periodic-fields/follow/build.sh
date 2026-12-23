#!/usr/bin/env bash
set -euo pipefail
mkdir -p work follow/data
/usr/bin/g++ -std=c++17 -O3 -march=native -fopenmp -fPIC -shared follow/fields.cpp -o work/fields.so
python3 - <<'PY'
import sys;sys.path.insert(0,"release")
from build import source
from pathlib import Path
import subprocess
h=Path('release/cusp.h').read_text()
assert h.count('constexpr double cutoff=1.3;')==1
s=source(54).replace('#include "cusp.h"',h.replace('constexpr double cutoff=1.3;', 'constexpr double cutoff=.85;'))
subprocess.run('/usr/bin/g++ -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC -x c++ - -lopenblas -o work/short.so'.split(),input=s,text=True,check=True)
PY
