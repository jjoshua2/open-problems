# held-out cells, untrained, common samples; run only when every fit is done
cd /home/claude/runs; J=../bf/research/hubbard-backflow/jmulti.py
[ -f queue.done ] || { echo "fits not done"; exit 1; }
S=100; for c in 6,48,126 8,48,168 6,64,168 6,48,132; do S=$((S+1)); n=h_${c//,/-}; python3 -u $J $c $n.npz $S 128 64 150 A1.npz A2.npz B1.npz B2.npz D1.npz C1.npz a1.npz b1.npz >> $n.log 2>&1; done
echo done > eval.done
