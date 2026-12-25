# again.sh CELL RS STEPS: more training of a finished state
export JAX_PLATFORMS=cpu; cd /home/user/lq; [ -f c$1_$2_1.npz ] || { mv c$1_$2.npz c$1_$2_1.npz; mv c$1_$2.npz.stat.npz c$1_$2_1.npz.stat.npz; mv c$1_$2.log c$1_$2_1.log; }
/home/user/v/bin/python /home/user/gr/qmbl-gas-rounds/train/train.py c$1_$2_1.npz c$1_$2.npz --iters $3 --nw 1024 --moves 7 --burn 20 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat c$1_$2_1.npz.stat.npz --quiet 1 --settle 0.5 > c$1_$2.log 2>&1
