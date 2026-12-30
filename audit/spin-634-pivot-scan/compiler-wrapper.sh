#!/bin/bash
# Recheck the older x86-64-v3 instruction set on a newer CPU. Keep all other flags.
set -eu
args=()
for a in "$@";do
    if [[ "$a" == -march=native ]];then a=-march=x86-64-v3;fi
    args+=("$a")
done
exec /usr/bin/g++ "${args[@]}"
