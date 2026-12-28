#!/bin/bash
# Static launcher and a fresh destination for every pass. Leave the replica in work/.
source flex24/env.sh
here=$PWD
replica=$(mktemp -d "$here/work/flex24/recheck-XXXXXXXX")
echo "$replica"
mkdir -p "$replica/flex24/data"
cp flex24/{*.py,*.sh,*.cpp} "$replica/flex24/"
cp flex24/data/angular[GC].json "$replica/flex24/data/"
for mod in day grid motion guide31 follow release winding spinsector competition lowq spinfit spectra joint response exchange work; do
    ln -s "$here/$mod" "$replica/$mod"
done
(
    cd "$replica"
    bash -n flex24/replay.sh
    bash flex24/replay.sh other
)
heg_cpu python3 - "$replica" <<'PY'
from pathlib import Path
import json,sys
def stripped(d):
    if isinstance(d,dict):
        return {k:stripped(v) for k,v in d.items() if k not in ('seconds','ESSperScoringSecond','peakKiB')}
    if isinstance(d,list):
        return [stripped(v) for v in d]
    return d
for model in ('refit64','refit128','flex128'):
    file=Path('flex24/data',f'change_{model}.json')
    first,second=[stripped(json.loads(path.read_bytes())) for path in (file,Path(sys.argv[1])/file)]
    assert len(first['jobs'])==16 and first==second
    print('all non-timing results match',model)
PY
