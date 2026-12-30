"""Check the molecular worker estimate on a CPU with two or more available cores."""
from unittest.mock import patch
from types import SimpleNamespace
import json
import numpy as np
import jax
from qrec_verify import molecule, rowbatch


class Energy:
    def lower(self, _):
        return self

    def compile(self):
        return self

    def memory_analysis(self):
        return SimpleNamespace(temp_size_in_bytes=80, output_size_in_bytes=20)

    def __call__(self, x):
        return x.sum(axis=1)


assert jax.default_backend() == 'cpu'
points = np.arange(28.).reshape(14, 2)
out = []
for free, expected in [(None, 1), (0, 1), (160, 1), (350, 2), (2048, 4)]:
    with patch.object(rowbatch, 'free_memory', return_value=free), patch('os.sched_getaffinity', return_value=set(range(6))):
        energy, count = molecule.auto_workers(Energy(), 4, 2, len(points))
    assert count == expected
    y = np.concatenate([energy(points[k:k+4]) for k in range(0, len(points), 4)])
    np.testing.assert_array_equal(y, points.sum(axis=1))
    out.append(dict(free_bytes=free, workers=count, output_equal=True))
print(json.dumps(out, indent=2))
