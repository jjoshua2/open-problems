"""Import shim: make joint/direct.py (which exports Path and Parent) win over the root direct.py,
and keep origins/ off the front of sys.path (it shadows joint/transfer.py)."""
import sys
def fix():
    sys.path[:] = [p for p in sys.path if p not in ('joint','origins')]
    sys.path.insert(0,'joint')
fix()
