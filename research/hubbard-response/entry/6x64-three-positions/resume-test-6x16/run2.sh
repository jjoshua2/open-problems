cd /home/claude/n04/rt/$1; export JAX_PLATFORMS=cpu
exec ../../../vres/bin/python -u /home/claude/index-frozen2/verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --chunk-size 65536 --host-chunk 65536 --max-hours 1 --second --seed 777 --min-samples 8192 --sigma-target 1 --out card.json --progress prog.txt >> out.txt 2>&1
