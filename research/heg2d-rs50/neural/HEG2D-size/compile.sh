#!/bin/bash
set -eo pipefail
source env.sh
bash ../HEG2D-hierarchy/compile.sh
python prepare.py
# Allow the stored scalar cutoff to pass through JAX tracing in the independent check.
sed -i "s/float(instance.get('cutoff',L\/2))/instance.get('cutoff',L\/2)/" _state.py
