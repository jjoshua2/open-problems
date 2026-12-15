set -eu
for s in 644371 644372 644491 644492;do
  until [ -s "coupled/$s.npz" ]; do sleep 3; done
  sleep 1
  python prep_coupled.py "$s"
  python cache_coupled.py "$s"
  python push_coupled.py "$s"
done
