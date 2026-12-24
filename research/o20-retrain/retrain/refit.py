import sys
from pathlib import Path
import length_fit as lf
lf.folder=Path('/workspace/o20_init_lock/retrain/length')
j=int(sys.argv[1])
for tag in sys.argv[2:]:
    lf.train(tag,j)
