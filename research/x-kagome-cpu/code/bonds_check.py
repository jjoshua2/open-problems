import sys, json, numpy as np
sys.path.insert(0, '/workspace/hubbard/research-index/verifier')
from qrec_verify import hamiltonians as H, instance as I
import pair
for name in ['kagome-2x2_12_P','kagome-8x8_192_P','kagome-10x10_300_P','kagome-16x16_768_P','kagome-20x20_1200_P']:
    d = json.load(open(f'/workspace/hubbard/qmbl/data/Heisenberg/{name}.json'))
    kind, ext = I.frustrated_dims(d)
    cl = H.frustrated_cluster(kind, ext)
    vb = sorted(tuple(sorted(b[:2])) for b in cl['nn'])
    L, M = ext
    pb = sorted(tuple(sorted(b[:2])) for b in pair.kagome(L, M))
    print(name, kind, ext, 'verifier bonds', len(vb), 'ours', len(pb), 'same', vb == pb)
