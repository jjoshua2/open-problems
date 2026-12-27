import sys, numpy as np, itertools
sys.path.insert(0, '/workspace/hubbard/verifier-rs26')
from qrec_verify.hamiltonians import frustrated_cluster
def pyro(kind, ext):
    cl = frustrated_cluster(kind, ext)
    return len(cl['coords']), [(i, j) for i, j, _ in cl['nn']], np.array(cl['coords'])
if __name__ == '__main__':
    for kind, ext in (('pyrochlore-cubic', (1,1,1)), ('pyrochlore', (2,2,2)), ('pyrochlore-cubic', (2,2,2)), ('pyrochlore-cubic', (4,4,4))):
        N, b, c = pyro(kind, ext); print(kind, ext, N, len(b))
