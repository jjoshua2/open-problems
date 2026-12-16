set -eu
source env.sh
sha256sum -c --quiet SHA256SUMS
sha256sum -c --quiet prediction.sha256
python report.py
python stability.py
python calibrate.py
python neural_split.py
bash ../HEG2D-hierarchy/compile.sh
python stress_law.py
python extrapolate.py
python direct.py --blocked
python direct.py
