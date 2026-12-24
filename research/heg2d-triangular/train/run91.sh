#!/bin/bash
# run91.sh PID RS SOURCE : waits for PID, then trains 91 electrons
while kill -0 $1 2>/dev/null; do sleep 5; done
cd /home/claude/pmt/qmbl-heg2d-pair-motion/train
export VERIFIER=/home/claude/w/verifier RS1=30 NUP1=69 NDN1=0
/home/claude/w/vv/bin/python -u cell.py 91 91 $2 $3 /home/claude/pmt/t91_$2 /home/claude/pmt/t91_P_91_0_$2.json --until train
