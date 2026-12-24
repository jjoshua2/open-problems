cd /home/claude/runs; while [ ! -f queue.done ]; do sleep 5; done
F=../bf/research/hubbard-backflow/jfit.py; O="--steps 40 --lr 0.1 --lr1 0.02 --shift 0.1 --save_min 3"
python3 -u $F --out a1 --cells "6,16,42,4096" --seed 1 $O > a1.out 2>&1
python3 -u $F --out b1 --cells "6,16,42,1024;8,16,56,640;6,32,84,640" --seed 1 $O > b1.out 2>&1
sed -i 's/D1.npz C1.npz >>/D1.npz C1.npz a1.npz b1.npz >>/' eval.sh; bash eval.sh
