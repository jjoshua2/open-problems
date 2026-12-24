# equal samples-times-cost a step, same steps, same schedule; resumable (rerun this script)
cd /home/claude/runs; F=../bf/research/hubbard-backflow/jfit.py; O="--steps 120 --lr 0.1 --lr1 0.02 --shift 0.1 --save_min 3"
A="6,16,42,12288"; B="6,16,42,3072;8,16,56,2048;6,32,84,2048"; C="8,16,56,7168"; D="6,32,84,4096"
run() { python3 -u $F --out $1 --cells "$2" --seed $3 $O > $1.out 2>&1; }
run A1 "$A" 1; run B1 "$B" 1; run A2 "$A" 1002; run B2 "$B" 1002; run D1 "$D" 1; run C1 "$C" 1
echo done > queue.done
