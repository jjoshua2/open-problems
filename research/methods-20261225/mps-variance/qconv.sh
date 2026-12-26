#!/bin/bash
# converged 6x6 ramp: exact E+var after each PROPERLY converged chi stage
cd /tmp/mv
rm -rf /tmp/mv/stc/6x6_J0.4_h4_ysnake
mkdir -p /tmp/mv/stc
for d in 60 100 160 250 400; do
  if [ ! -f /tmp/mv/stc/6x6_J0.4_h4_ysnake/state.json ] || ! python3 -c "import json; st=json.load(open('/tmp/mv/stc/6x6_J0.4_h4_ysnake/state.json')); import sys; sys.exit(0 if str($d) in st.get('convlog',{}) and st['convlog'][str($d)].get('converged') else 1)" 2>/dev/null; then
    /tmp/r4 /tmp/b2-venv/bin/python -u runconv.py 6 6 0.4 4 $d 4 /tmp/mv/stc ysnake 2>&1 | grep -E "clean|noise|DONE" | tail -30
  fi
  /tmp/r4 /tmp/b2-venv/bin/python -u export.py 6 6 0.4 4 /tmp/mv/sc_6x6_$d.h5 ysnake /tmp/mv/stc >/dev/null 2>&1
  /tmp/r4 /tmp/qmbl-tenpy-venv/bin/python var.py /tmp/mv/sc_6x6_$d.h5 /tmp/mv/i_6x6_h4.json 2>&1 | grep -E "path|H2"
done
echo CONVDONE
