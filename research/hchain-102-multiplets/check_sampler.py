"""Two equal prefix blocks. Only suffix norms distinguish the outcomes."""

from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from born import draw

toy = SimpleNamespace(
    tensors=[
        {(0, 0, 1, 1): np.ones((1, 1)), (0, 0, 1, -1): np.ones((1, 1))},
        {(1, 1, 1, -1): np.array([[0.6]]), (1, -1, 1, 1): np.array([[0.8]])},
    ]
)
with patch("born.blocks", lambda t, i, n: t):
    x, lp, checks = draw(toy, 10000, 42)
first_up = x[:, 2]
np.testing.assert_allclose(
    np.exp(lp), np.where(first_up == 1, 0.36, 0.64), atol=1e-15, rtol=0
)
if abs(first_up.mean() - 0.36) > 0.03:
    raise ValueError(first_up.mean())
print(first_up.mean(), checks)
