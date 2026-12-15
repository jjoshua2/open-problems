# SPDX-License-Identifier: Apache-2.0
"""Directly compare to the eight-shell spin-response state on the same configurations."""
import flow_bridge
from prep_geometry import prep,raw,ProcessPoolExecutor
flow_bridge.folder=prep.folder
flow_bridge.raw=raw
if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:list(pool.map(flow_bridge.bridge,prep.newseeds))
