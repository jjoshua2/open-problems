#!/bin/bash
# State of a cell from theory, then one training step in about 40 collective changes.
# usage: cell.sh lattice N_up rs "q2max of U and Y, of S and T, Dmax of the lifts, q2max of the three-electron terms" samples folder [seed]
# Writes theory_<cell>.txt (nothing trained), fo_<cell>.* (forces) and state_<cell>.txt into the folder. A further step: START=state_<cell>.txt cell.sh ... another-folder
set -e
here=$(cd "$(dirname "$0")" && pwd); lattice=$1; up=$2; rs=$3; read -r J S D Q <<< "$4"; samples=$5; mkdir -p "$6"; [ -n "$START" ] && START=$(realpath "$START"); cd "$6"
export OPENBLAS_NUM_THREADS=1; c=${lattice}_${up}_$rs
if [ -n "$START" ]; then cp "$START" theory_$c.txt; else python3 $here/../theory/derive.py $lattice $up $up $rs theory_$c.txt $J $S $D $Q; fi
python3 $here/modes.py $lattice $((2 * up)) $rs theory_$c.txt changes_$c.txt
$here/../engine/matrices $lattice $up $up $rs $J $J $S $S $Q $D theory_$c.txt fo_$c $samples @changes_$c.txt ${7:-11}
python3 $here/curvature.py changes_$c.txt $lattice $up $rs "$J $S $D $Q" fo_$c.npy > curvature_$c.log
python3 $here/step.py fo_$c theory_$c.txt changes_$c.txt state_$c.txt
