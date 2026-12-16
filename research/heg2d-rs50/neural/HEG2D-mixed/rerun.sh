#!/bin/bash
set -eu
# The locked script assigned compressed starts before creating x.
# Change the insertion point to the following line after initialization.
sed "s/('par=params()','x\[1::2\]/('w=logratio(x)','x[1::2]/;s/    par=params()')/    w=logratio(x)')/" third.py > bridge_fixed.py
python bridge_fixed.py --generate --write
