"""Separate prospective sign test at previously unused lengths AND spacings."""
import json
import sys
import time

from transfer import predict
from weight import evaluate

PAIRS = [(n, r) for n in (20, 70) for r in (1.75, 2.05, 2.55, 3.25, 3.75)]


if __name__ == '__main__':
    j = PAIRS[int(sys.argv[1])]
    t = time.process_time()
    z = predict(*j, 'ccpvqz')
    print(json.dumps(dict(**z, cpu=time.process_time()-t), allow_nan=False), flush=True)
    evaluate(*j, 'ccpvqz')
