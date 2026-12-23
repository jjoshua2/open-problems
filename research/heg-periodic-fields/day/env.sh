# Source from the research root. Reserve the configured number of workers for a single stage.
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} CUDA_VISIBLE_DEVICES=''
export PYTHONPATH=day:follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
if (( OMP_NUM_THREADS > 16 || OMP_NUM_THREADS < 1 )); then export OMP_NUM_THREADS=16; fi
mkdir -p work/day day/data
research_cpu() { nice -n 12 python3 "$@"; }
measure() {
  if [[ -s work/day/$1.npz && -s day/data/$1.json ]]; then
    research_cpu -c 'import sys,json;assert json.load(open("day/data/"+sys.argv[1]+".json")).get("valid",True)' "$1"
    echo "Already present $1"
    return 0
  fi
  date -u
  research_cpu day/sample2.py "$@"
}
gas_measure() {
  if [[ -s work/day/$1.npz && -s day/data/$1.json ]]; then
    research_cpu -c 'import sys,json; assert json.load(open("day/data/"+sys.argv[1]+".json"))["valid"]' "$1"
    echo "Already present $1"
    return 0
  fi
  date -u
  research_cpu day/gas.py "$@"
}
