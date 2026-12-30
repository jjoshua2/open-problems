#!/bin/bash
# Copy the pair folder to the shared folder whenever a save changes (checks every 60 s).
D=/mnt/project-files/n04-spin-order/6x64-pair; mkdir -p $D/pair-01; cd /home/claude/n04/r64t
cp run.sh save.sh instance.json host_state.py fast_host.cpp configs.npz state.npz $D/
while :; do for f in pair-01/* pair-01.out; do [ -f $f ] && [ $f -nt $D/$f ] && cp $f $D/$f.part && mv $D/$f.part $D/$f; done; sleep 60; done
