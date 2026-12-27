# Source in research/heg-periodic-fields. Four physical cores on this host.
set -euo pipefail
export HEG_CORES=${HEG_CORES:-16,18,20,26}
IFS=, read -ra ids <<<"$HEG_CORES"
if (( ${#ids[@]} != 4 )); then echo 'Set HEG_CORES to four distinct comma-separated CPU IDs' >&2; return 2; fi
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu OMP_WAIT_POLICY=PASSIVE
export OMP_PLACES="{${ids[0]}},{${ids[1]}},{${ids[2]}},{${ids[3]}}" OMP_PROC_BIND=close
source grid/env.sh
export PYTHONPATH=flex24:motion:guide31:$PYTHONPATH
ulimit -v 4000000
mkdir -p work/motion work/flex24 flex24/data motion/data
heg_cpu() { nice -n 19 taskset -c "$HEG_CORES" "$@"; }
run_heg() { heg_cpu /usr/bin/time -f 'wall %e RSS %M user %U sys %S' python3 -u "$@"; }
