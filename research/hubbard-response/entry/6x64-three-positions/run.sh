#!/bin/bash
# Start, or continue after a stop: the same line, directory, files, machine type and pin.
cd /home/claude/n04/r64t; export JAX_PLATFORMS=cpu
exec ../../vres/bin/python -u /home/claude/index-frozen2/verify.py pair --instance-file instance.json --state python:host_state.py:build --params state.npz --configs configs.npz --chunk-size 65536 --host-chunk 65536 --max-hours 40 --dir pair-01 >> pair-01.out 2>&1
