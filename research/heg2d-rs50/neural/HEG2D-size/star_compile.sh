#!/bin/bash
set -eo pipefail
# Smaller cells require a wider stencil for the fixed spacing-range Gaussians.
sed -e 's/k=-2;k<=2/k=-4;k<=4/' -e 's/l=-2;l<=2/l=-4;l<=4/' cell_radial.cpp | g++ -x c++ - -shared -fPIC -O3 -o star_radial.so
