#!/bin/bash
# all steps in order; each finished step leaves a mark in done/, so the chain can be started again after a restart
exec 9>/home/user/lq/chain.lock; flock -n 9 || exit
export JAX_PLATFORMS=cpu; cd /home/user/lq; P=/home/user/v/bin/python; T=/home/user/gr/qmbl-gas-rounds/train
step() { m=done/$1; shift; [ -f $m ] && return; "$@" && touch $m; }
carry() { $P fromq2.py q$1_$3.npz $2_$3.json d$1_$3.npz --walkers ${W:-256} --seconds $6 --teach c$4_$5.npz q$4_$5.npz > d$1_$3.log 2>&1; }  # N INSTANCE RS from-N from-RS seconds
train() { $P $T/train.py d$1_$2.npz c$1_$2.npz --iters $5 --nw 1024 --moves 7 --burn 20 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat c$3_$4.npz.stat.npz --quiet 1 --settle 0.5 > c$1_$2.log 2>&1; }  # N RS from-N from-RS steps
A=50; for R in 60 70 80; do step carry136_$R carry 136 fcc_136_P_85_51 $R 136 $A 100; step train136_$R train 136 $R 136 $A 14; A=$R; done
for R in 40 50 60 70 80; do step fin136_$R env OWN=8192 ./finish.sh /home/user/lq/c136_$R.npz fcc_136_P_85_51_$R noscore; done
for R in 30 80; do step score136_$R ./finish.sh /home/user/lq/c136_$R.npz fcc_136_P_85_51_$R; done
for c in 184a:fcc_184_P_115_69 232:fcc_232_P_145_87; do N=${c%%:*}; I=${c#*:}; for R in 40 30 50 60 70 80; do
  W=128 step carryb${N}_$R carry $N $I $R 136 $R 400; step train${N}_$R train $N $R 136 $R 10; step fin${N}_$R env OWN=8192 ./finish.sh /home/user/lq/c${N}_$R.npz ${I}_$R noscore
done; done
