#!/usr/bin/env bash
# lane.sh CORE "PR SEED args" ...: jobs one after another on one core until STOP exists
cd /home/claude/q04; C=$1; shift
for J in "$@"; do [ -e STOP ] && break; set -- $J; echo "$(date -u +%H:%M) core $C $J" >> out/started.txt; if [ "$3" = --second ]; then TAG=s_$2 ./runk.sh $1 $2 $C --second; else ./runk.sh $1 $2 $C; fi; done
