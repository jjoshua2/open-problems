#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# From the research root of a committed candidate, after claiming new work.
# prepare only exports inputs and numbered scripts. run starts fresh sampling.
set -euo pipefail
action=${1:?prepare or run}
dest=${2:?new absolute export path}
j=${3:?replicate number from 1 to 99}
[[ $dest == /* && ! -e $dest && $j =~ ^[1-9][0-9]?$ ]]
case "$action" in
    prepare) ;;
    run)
        : "${INDEX:?Set INDEX to your own research-index checkout}"
        sh "$INDEX/start.sh"
        python3 -B "$INDEX/verify.py" --pins
        ;;
    *) exit 2 ;;
esac
export HEG_CORES=${HEG_CORES:-16,18,20,26}
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE PYTHONDONTWRITEBYTECODE=1
pin=$(git -C ../.. rev-parse HEAD)
mkdir "$dest"
echo "$pin" > "$dest/source.commit"
# Include the source generators and lattice headers needed by release/build.py.
nice -n19 taskset -c "$HEG_CORES" git -C ../.. archive "$pin":research/heg-periodic-fields \
    | nice -n19 taskset -c "$HEG_CORES" tar -xf - -C "$dest"
cd "$dest"
python3 -B - "$j" <<'SETUP'
from pathlib import Path
import sys,json
root=Path('dilation33')
data=root/'data'
stored=root/'archived'
stored.mkdir()
for file in list(data.glob('fresh*.json'))+list(data.glob('directC*.json')):
    file.rename(stored/file.name)
offset=100*int(sys.argv[1])
seeds=[]
for name,base in [('fresh128.py',94200100),('freshC.py',94400110)]:
    path=root/name
    raw=path.read_text()
    assert raw.count(str(base))==2
    raw=raw.replace(str(base),str(base+offset))
    if name=='freshC.py':
        short='32 if test else 1024'
        assert raw.count(short)==2
        raw=raw.replace(short,'32 if test else 4096')
    compile(raw,str(path),'exec')
    path.write_text(raw)
    for z in (0,1000000):
        for t in range(2):
            seed=base+offset+z+t
            seeds.append(seed)
            if name=='freshC.py':
                seeds.append(seed+300000)
assert len(seeds)==len(set(seeds))
for f in (*data.glob('carry*.json'),*data.glob('local*.json'),*stored.glob('*.json')):
    c=json.loads(f.read_bytes()).get('cfg',{})
    assert set(seeds).isdisjoint([c.get('seed'),c.get('shift')])
print('Seeds including smoke and shift',seeds)
SETUP
sha256sum dilation33/{fresh128,freshC,splitsC,audit_repeat}.py dilation33/data/fit*json > new-inputs.sha256
if [[ $action == prepare ]]; then exit 0; fi
# The shared request has now been refreshed. These are native research jobs.
source flex24/env.sh
export PYTHONPATH=dilation33:range12:$PYTHONPATH
run_heg dilation33/audit_repeat.py fixture
bash dilation33/run.sh build
for trial in fresh128 freshC; do
    for stage in smoke sample reduce; do
        sha256sum --quiet -c new-inputs.sha256
        run_heg "dilation33/$trial.py" "$stage"
        sha256sum dilation33/data/"${trial/freshC/directC}"*.json > "$trial-$stage.sha256"
    done
done
sha256sum --quiet -c new-inputs.sha256
run_heg dilation33/audit_repeat.py repeat
sha256sum dilation33/data/{fresh,directC}*.json > new-results.sha256
