#!/bin/bash
# usage: runbg.sh logfile cmd...
log=$1; shift
cd /workspace/x_bcc27_pol
source env.sh
setsid nohup $PY "$@" > "$log" 2>&1 < /dev/null &
echo started $!
