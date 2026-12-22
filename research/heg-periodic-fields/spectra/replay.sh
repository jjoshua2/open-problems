#!/usr/bin/env bash
# From research/heg-periodic-fields in a disposable checkout. No prior local samples required.
set -eu
export PYTHONPATH=spectra:joint:response:exchange OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OMP_WAIT_POLICY=PASSIVE
mkdir -p ../banks spectra/data
bash lattice/build.sh
python lattice/backflow_build.py
bash exchange/build.sh
python return/adapt.py
python return/native.py
python response/build.py
python response/fast.py
bash joint/build.sh
for k in radial pairs fourier;do
  g++ -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno spectra/$k.cpp -o spectra/$k.so
done
python spectra/native.py
python - <<'PY'
from base import *
for id in ('F30','C30','F32','C32','F31','F33','C31','C33','B90','S74','S114','X90'):
    m=Parent(id)
    keys=[] if id in ('F31','F33','C31','C33') else ['q','j0','j1']
    if id!='X90':keys+=['f']
    for a in keys:
        z=getj(a+id);p=np.array(z['params'])
        y=m.draw(p,z['seed'],*z['spec'])
        np.testing.assert_allclose(desc(y)['E'],z['stats']['E'],atol=1.e-5,rtol=1.e-8)
        np.save(cache/(a+id),y)
for id in ('S74','S114','B90'):
    m,p,m.lib=setup(id);z=getj('direct'+id)
    y=m.draw(p,z['seed'],*z['spec']);np.save(cache/('direct'+id),y)
PY
python spectra/base.py
python spectra/scan.py directS74 directB90 directS114 combo0
python spectra/validate.py S74 S114 B90
python -c 'from validate import runp;runp("B90","Dsoft",153090000,(16,848,4400,7),"repeat")'
python -c 'from validate import runp;runp("S114","P25",153114000,(24,832,5600,7),"repeat")'
python spectra/cachecheck.py
python spectra/pairtest.py
python spectra/combined.py S114 S74 S114repeat
python spectra/extended.py
python spectra/extra_run.py 114 74
python spectra/paired.py
python spectra/check_ext.py
python spectra/transport.py S74 B90 S114 F32 B75 B100 F34 S40
python spectra/canonical.py F30 F32 C30 C32 S74 B90 S114 X90
python spectra/caps.py F30 F32 S74 B90
python spectra/tri.py F32 F30 F31 F33 C32 C30 C31 C33
python joint/phase.py
python spectra/sample.py
python spectra/spin.py
python spectra/repeat.py
python spectra/law.py test
python spectra/tail.py
python spectra/law64.py
python spectra/density.py
python spectra/splits.py
python spectra/report.py
