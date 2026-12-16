# SPDX-License-Identifier: Apache-2.0
"""Zero training iterations at the target size."""
from train import initialize,export,tag
u,c,p=initialize()
export(u,c,p,'params.npz')
