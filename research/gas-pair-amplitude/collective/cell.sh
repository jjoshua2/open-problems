#!/bin/bash
# State of a cell from theory, corrected by a law or trained in about 40 collective changes. Closed shells, unpolarized.
# usage: cell.sh lattice N_up rs "q2max of U and Y, of S and T, Dmax of the lifts, q2max of the three-electron terms" folder [samples] [law.txt] [seed]
# Writes into the folder, <cell> = lattice_Nup_rs:
#   theory_<cell>.txt   nothing trained
#   law_<cell>.txt      theory corrected by the law, no sample of this cell needed
#                       (law_spin.txt: the theory with the spin rule, better from rs 5 up and in small cells)
#   state_<cell>.txt    theory and one step from the forces in this cell (samples > 0), with the law as its centre if there is one
set -e
here=$(cd "$(dirname "$0")" && pwd); lattice=$1; up=$2; rs=$3; read -r J S D Q <<< "$4"; samples=${6:-0}; law=$7; [ -n "$law" ] && law=$(realpath "$law"); rule=; [ -n "$law" ] && head -1 "$law" | grep -q "spin rule" && rule="spin=0,0 cut=1.5,2.2"; mkdir -p "$5"; cd "$5"
export OPENBLAS_NUM_THREADS=1; c=${lattice}_${up}_$rs
python3 $here/../theory/derive.py $lattice $up $up $rs theory_$c.txt $J $S $D $Q like=$S $rule
python3 $here/../theory/derive.py $lattice $up $up $rs strong_$c.txt $J $S $D $Q like=$S three=1.5 $rule > /dev/null
[ -n "$law" ] && python3 $here/law.py apply $lattice $((2 * up)) $rs theory_$c.txt strong_$c.txt "$law" law_$c.txt
[ "$samples" -gt 0 ] || exit 0
python3 $here/modes.py $lattice $((2 * up)) $rs theory_$c.txt strong_$c.txt changes_$c.txt parts_$c.txt
$here/../engine/matrices $lattice $up $up $rs $J $J $S $S $Q $D theory_$c.txt fo_$c $samples @parts_$c.txt ${8:-11}
python3 $here/curvature.py changes_$c.txt $lattice $up $rs "$J $S $D $Q" fo_$c.npy > curvature_$c.log
if [ -n "$law" ]; then python3 $here/step.py . $c state_$c.txt 100 "$law"; else python3 $here/step.py . $c state_$c.txt; fi
