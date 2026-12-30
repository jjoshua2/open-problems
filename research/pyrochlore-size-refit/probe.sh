set -eu
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_ENABLE_X64=true JAX_PLATFORMS=cpu OMP_WAIT_POLICY=PASSIVE
for n in 96 108; do
  for check in logpsi-check probe; do
    flags=()
    if [[ "$check" = logpsi-check ]];then flags=(--configs ref$n.npz);fi
    python "$1" "$check" --instance-file pyrochlore-*_${n}_P.json --state c:host.so --params state$n.dat "${flags[@]}" --out "$check$n.json" >"$check$n.log" 2>&1
  done
done
