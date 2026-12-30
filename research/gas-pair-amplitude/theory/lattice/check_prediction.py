"""Run the prediction without an ED file and compare against a frozen variational result."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import re
import runpy
import sys
from unittest.mock import patch

import ed
import numpy as np


def test_no_exact_input():
    script = Path(__file__).with_name("energy.py")
    stream = StringIO()
    with patch.object(sys, "argv", [str(script), "4"]), \
            patch.object(ed, "ground", side_effect=AssertionError("called ground")), \
            patch.object(np, "load", side_effect=AssertionError("loaded checkpoint")), \
            redirect_stdout(stream):
        result = runpy.run_path(str(script), run_name="__main__")
    assert len(result["cl"]) == 28
    line = next(s for s in stream.getvalue().splitlines()
                if s.startswith("pair factor, free pair amplitudes"))
    # Only previously frozen trial energies. No exact target in this test.
    energies = [float(x) for x in re.findall(r"-?\d+\.\d+", line)]
    np.testing.assert_allclose(
        energies, [-19.5746260486, -19.5784740693, 0.0038480207, -19.5588722817],
        rtol=0, atol=2e-7,
    )


if __name__ == "__main__":
    test_no_exact_input()
    print("passed 4x4 U=4 without an exact input")
