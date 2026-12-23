"""Load the pinned JAX states that prepare.sh fetched, and the packaged state."""
import importlib.util
import os
from pathlib import Path


def module(path):
    spec = importlib.util.spec_from_file_location(Path(path).stem, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def crowding():
    return module(Path(os.environ["WORK"]) / "pinned_crowding.py")


def pr95():
    return module(Path(os.environ["WORK"]) / "pinned_pr95.py")


def packaged():
    return module(Path(__file__).resolve().parents[1] / "state.py")


CHECKPOINT = Path(__file__).resolve().parents[1] / "checkpoint.npz"
