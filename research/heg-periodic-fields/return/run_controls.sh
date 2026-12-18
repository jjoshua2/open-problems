set -eu
for x in "$@"; do
  python -u return/controls.py eval "$x"
done
