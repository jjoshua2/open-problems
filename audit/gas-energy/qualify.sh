set -euo pipefail
export INDEX="$GITHUB_WORKSPACE"
export W="$INDEX/audit/gas-energy" V="$INDEX/audit/gas-replica" P="$INDEX/audit/gas-warm" D="$INDEX/audit/gas-order" R="$INDEX/audit/gas-refit" A="$INDEX/audit/gas-transfer" B="$INDEX/audit/bcc64"
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu XLA_FLAGS=--xla_cpu_multi_thread_eigen=false OMP_NUM_THREADS=4
export COMMON="$W:$V:$P:$D:$R:$A:$B:$INDEX/scorer"
g++ --version
lscpu | head -22
python -m pip install --disable-pip-version-check 'numpy==2.5.3' 'scipy==1.18.1' 'jax[cpu]==0.8.3' 'flatbuffers==25.12.19'
mkdir -p "$INDEX/data-run"
cd "$INDEX/data-run"
if [[ "$CELL" == bcc ]]; then
  src="$INDEX/source/qmbl-gas-rounds"
  cp "$R"/bcc/{train100.json,check-joint.json,joint.npz,matched.npz,motion.npz} .
else
  src="$INDEX/source/qmbl-gas-rounds-spin"
  cp "$D"/fcc/{models.json,numerics.json,ordinary.npz,robust.npz} .
fi
export PYTHONPATH="$src/train:$src:$COMMON"
python -c 'from qrec_verify import stats, continuum, molecule; import report_warm, long_report, order, spin_count'
if [[ "$CELL" == fcc ]]; then python "$A/probe136.py" > probe.json; fi
OMP_NUM_THREADS=1 python -u "$V/native.py" "$CELL"
cat native.json
