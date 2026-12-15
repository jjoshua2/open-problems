set -eu
for id in "$@";do
  until test -f "evolve/$id.npz";do sleep 3;done
  sleep 1
  python prep_evolve.py "$id"
  python cache_evolve.py "$id"
  python compare_evolve.py "$id" baseline path deep
done
