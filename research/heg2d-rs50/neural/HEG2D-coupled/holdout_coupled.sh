set -eu
for s in 644611 644612;do
  until [ -s "coupled/$s.npz" ]; do sleep 3; done
  sleep 1
  python prep_coupled.py "$s"
  python cache_coupled.py "$s"
  python push_coupled.py "$s"
  python -c "from eval_coupled import *; pool=ProcessPoolExecutor(6); run(pool,[$s],'base');run(pool,[$s],'compressed');run(pool,[$s],'moderate');pool.shutdown()"
done
