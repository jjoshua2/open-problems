set -euo pipefail
source grid/env.sh
# Pooled primary arms with absolute raw residual over three chain standard errors.
research_cpu grid/mixture.py gridG64r30{T,U}11 gridG64r33{T,U}1{0,1} gridG128r33{T,U}10 gridG128r31{T,U}10 gridG128r32{T,U}11
