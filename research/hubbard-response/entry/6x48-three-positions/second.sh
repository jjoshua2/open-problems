#!/bin/bash
# technical retry of the second stage of pair-01 (state process killed for lack of memory at 122,880 samples): same frozen verifier, inputs and seed
cd /home/claude/n04/r48t; export JAX_PLATFORMS=cpu; O=/home/claude/index-frozen/verifier/op_verify.py; P=../../vres/bin/python; D=pair-01-retry
$P -u $O score --instance-file instance.json --state python:host_state.py:build --params state.npz --chunk-size 65536 --host-chunk 65536 --seed 2443867538 --out $D/second.json --max-hours 24 --progress $D/second.progress --second > $D/second.log 2>&1
echo "exit $?" > $D/second.exit
[ -f $D/second.json ] && { $P $O combine --instance-file instance.json pair-01/first.json $D/second.json --out $D/entry.json > $D/combine.log 2>&1; echo "exit $?" > $D/combine.exit; }
