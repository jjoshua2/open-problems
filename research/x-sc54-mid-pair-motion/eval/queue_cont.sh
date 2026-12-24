#!/bin/bash
# queue_cont.sh : after the rs 5 continuation training ends, evaluate continuation states with at most 2 engine processes at a time.
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; C=$D/train/ckpt
mine() { ps -eo args | grep '^/workspace/x_sc54_mid.*engine/' | grep -v -c grep; }
while ps -eo args | grep -q '^/workspace/x_sc54_mid.*engine/train'; do sleep 30; done
for job in "crowd 20 $C/rs20_cont_d0.5_step2.txt cont2" "crowd 10 $C/rs10_cont_d0.5_step2.txt cont2" "energy 20 20000 61 $C/rs20_cont_d0.5_step2.txt cont2" "energy 10 20000 61 $C/rs10_cont_d0.5_step2.txt cont2" "crowd 5 $C/rs5_cont_d1.0_step1.txt cont1" "energy 5 20000 61 $C/rs5_cont_d1.0_step1.txt cont1" "energy 5 20000 62 $C/rs5_cont_d1.0_step0.txt cont0"; do
  while [ $(mine) -ge 2 ]; do sleep 20; done
  set -- $job
  if [ $1 = crowd ]; then nohup setsid bash $D/eval/run_crowd.sh $2 $3 $4 > /dev/null 2>&1 &
  else nohup setsid bash $D/eval/run_energy.sh $2 $3 $4 $5 $6 > /dev/null 2>&1 & fi
  sleep 10
done
