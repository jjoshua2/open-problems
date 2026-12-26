#!/bin/bash
set -eu
cd "$(dirname "$0")"
# Use the same determinant, response and sign, also return C=c0+c.f.
sed 's/o\[2\]=0;/o[2]=c0+cs;/' orbit.cpp > response_part.cpp
grep -Fq 'o[2]=c0+cs;' response_part.cpp
sed -e 's/orbit.cpp/response_part.cpp/g' -e 's/new.so/new_response.so/g' -e 's/orbit.so/response_part.so/g' build.sh | bash
