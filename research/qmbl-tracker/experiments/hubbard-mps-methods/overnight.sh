#!/bin/bash
# overnight: as production chi stages complete, snapshot->export->measure variance->extrapolate
# usage: nohup ./overnight.sh > overnight.log 2>&1 &
cd /tmp/b2tj
HP=/tmp/b2tj/hp/hub4x16_U8.0_n56_ysnake
measvar() {
  # $1 = chi label, $2 = h5 path
  cat > /tmp/b2tj/vmeas_$1.py <<PYEOF
import sys, os, time
os.environ.setdefault('JAX_PLATFORMS','cpu')
sys.path.insert(0, '/tmp/ri-devin/verifier')
import numpy as np, json
from qrec_verify import mps as M
import h5py
inst = json.load(open('/tmp/hub-prod/inst_4x16.json'))
f = M.load('$2', inst)
with h5py.File('$2') as h: order = list(np.asarray(h['site_order']))
mpo = M.build_mpo(inst, order)
t=time.time(); r1 = M.contract(f, mpo); t1=time.time()-t
print('E %.9f in %.0fs' % (r1['value'], t1), flush=True)
t=time.time(); r2 = M.contract(f, mpo, layers=2); t2=time.time()-t
H2=r2['value']; E=r1['value']
out=dict(chi='$1', E_total=E, var_total=H2-E*E, t_energy=t1, t_h2=t2)
print(json.dumps(out), flush=True)
json.dump(out, open('/tmp/b2tj/vmeas_$1.json','w'))
PYEOF
  taskset -c 8-11 ~/.venvs/qmbl-research/bin/python /tmp/b2tj/vmeas_$1.py > /tmp/b2tj/vmeas_$1.log 2>&1
}

for CHI in 750 1000; do
  # wait for the snapshot of this chi to appear
  while [ ! -d /tmp/b2tj/hp/snaps/chi$CHI ] && [ "$CHI" != "1000" ]; do sleep 300; done
  if [ "$CHI" == "1000" ]; then
    # chi1000 is the final state: wait for production to finish (state.json done count stops growing)
    while true; do
      D1=$(python3 -c "import json;print(json.load(open('$HP/state.json'))['done'])" 2>/dev/null)
      sleep 600
      D2=$(python3 -c "import json;print(json.load(open('$HP/state.json'))['done'])" 2>/dev/null)
      [ "$D1" == "$D2" ] && break
    done
    rm -rf /tmp/b2tj/exp1000root; mkdir -p /tmp/b2tj/exp1000root/hub4x16_U8.0_n56_ysnake
    cp -r $HP/ck /tmp/b2tj/exp1000root/hub4x16_U8.0_n56_ysnake/
    cp $HP/state.json /tmp/b2tj/exp1000root/hub4x16_U8.0_n56_ysnake/
    ROOT=/tmp/b2tj/exp1000root
  else
    rm -rf /tmp/b2tj/exp${CHI}root; mkdir -p /tmp/b2tj/exp${CHI}root/hub4x16_U8.0_n56_ysnake
    cp -r /tmp/b2tj/hp/snaps/chi$CHI /tmp/b2tj/exp${CHI}root/hub4x16_U8.0_n56_ysnake/ck
    cp $HP/state.json /tmp/b2tj/exp${CHI}root/hub4x16_U8.0_n56_ysnake/
    ROOT=/tmp/b2tj/exp${CHI}root
  fi
  echo "$(date +%H:%M) exporting chi$CHI"
  taskset -c 8-11 /tmp/b2-venv/bin/python hubexport.py 4 16 8 56 /tmp/b2tj/prod_chi$CHI.h5 ysnake $ROOT > exp$CHI.log 2>&1
  echo "$(date +%H:%M) measuring chi$CHI"
  measvar $CHI /tmp/b2tj/prod_chi$CHI.h5
  echo "$(date +%H:%M) chi$CHI done: $(cat /tmp/b2tj/vmeas_$CHI.json 2>/dev/null)"
done
echo "overnight pipeline complete"
