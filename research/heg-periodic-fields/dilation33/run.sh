#!/usr/bin/env bash
# From research/heg-periodic-fields in a disposable export. No downloads.
set -euo pipefail
source flex24/env.sh
export PYTHONPATH=dilation33:range12:$PYTHONPATH
export JAX_PLATFORMS=cpu PYTHONDONTWRITEBYTECODE=1
mkdir -p work/range12 work/dilation33 dilation33/data
cmd=${1:?use build, sample, fit, holdout, report, dilate, tails or structure}
shift
case "$cmd" in
    build)
        # Build just the necessary evaluators. Do not regenerate training data.
        heg_cpu /usr/bin/g++ --version
        heg_cpu python3 release/build.py 64 128
        heg_cpu python3 -c 'import compile2,gasbuild
for n in (64,128):
    compile2.build(n,True)
    gasbuild.build(n,capped=True)'
        for p in day/fourier:density flex24/angular:angular flex24/wide:wide range12/two:two; do
            src=${p%:*}
            heg_cpu /usr/bin/g++ -O3 -march=native -fopenmp -std=c++17 -fPIC -shared "$src.cpp" -o "work/${src%/*}/${p#*:}.so"
        done
        sha256sum work/{p64,p128,day/{density,polar64,polar128,gascap64,gascap128},flex24/{angular,wide},range12/two}.so > work/dilation33/build.sha256
        ;;
    sample|fit|holdout|dilate|tails|structure)
        sha256sum --quiet -c work/dilation33/build.sha256
        run_heg "dilation33/$cmd.py" "$@" ;;
    report) run_heg dilation33/ledger33.py "$@" ;;
    *) echo "Unknown stage $cmd" >&2; exit 2 ;;
esac
