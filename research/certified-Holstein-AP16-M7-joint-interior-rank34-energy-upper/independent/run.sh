#!/bin/bash
set -euo pipefail
(cd /tmp/ap16_interior_rank34; sha256sum -c /tmp/ap16_interior_rank34_peer/AUTHOR.sha256)
(cd /tmp/ap16_full_rank6; sha256sum -c /tmp/ap16_interior_rank34_peer/PRIOR.sha256)
(cd /tmp/ap16_full_rank6_peer; sha256sum -c /tmp/ap16_interior_rank34_peer/PRIOR-PEER.sha256)
(cd /tmp/ap16_center_m5;sha256sum -c /tmp/ap16_full_rank6/PARENT.sha256)
(cd /tmp/ap16_m5_residual;sha256sum -c /tmp/ap16_full_rank6/CONTROL.sha256)
(cd /tmp/ap16_m6_selected;sha256sum -c /tmp/ap16_full_rank6/SPARSE.sha256)
(cd /tmp/ap16_full_rank5;sha256sum -c /tmp/ap16_full_rank6/FULL5.sha256)
(cd /tmp/ap16_full_rank7;sha256sum -c /tmp/ap16_full_rank6/FULL7.sha256)
./audit > audit.log 2>&1
python check.py > check.log 2>&1
