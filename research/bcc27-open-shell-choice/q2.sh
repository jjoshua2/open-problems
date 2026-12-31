#!/bin/bash
export PATH=/home/claude/vver/bin:$PATH; cd /home/claude/c07
r(){ python fill.py $2 $3 $1 $4 16384 $5 > $1.log 2>&1; echo "$1 done $(date +%H:%M)"; }
r p_10_best 10 best 4; r p_10_lex 10 lex 4; r p_1_best 1 best 3; r p_1_lex 1 lex 3
