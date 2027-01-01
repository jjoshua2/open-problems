#!/usr/bin/env bash
# Run at the HEG research root. Use the committed response cards for fresh sampling.
set -euo pipefail
source flex24/env.sh
export PYTHONPATH=response33:matched33:dilation33:range12:$PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1
mkdir -p work/guide31 work/response33
sha256sum --quiet -c work/dilation33/build.sha256
cmd=${1:?stage}
shift
case "$cmd" in
    build)
        common=(-std=c++17 -O3 -march=native -fopenmp -shared -fPIC)
        heg_cpu g++ "${common[@]}" day/gram.cpp -lopenblas -o work/day/gram.so
        heg_cpu g++ "${common[@]}" guide31/values.cpp -o work/guide31/values.so ;;
    fit|screen|live|replay_response|signed_response)
        run_heg "response33/$cmd.py" "$@" ;;
    *) exit 2 ;;
esac
