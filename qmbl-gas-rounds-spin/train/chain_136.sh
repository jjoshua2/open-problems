while pgrep -f "again.sh 136 40" >/dev/null; do sleep 5; done
export JAX_PLATFORMS=cpu; cd /home/user/lq; P=/home/user/v/bin/python; T=/home/user/gr/qmbl-gas-rounds/train
$P fromq2.py q136_30.npz fcc_136_P_85_51_30.json d136_30.npz --walkers 128 --seconds 90 --teach c136_40.npz q136_40.npz > d136_30.log 2>&1
$P $T/train.py d136_30.npz c136_30.npz --iters 24 --nw 1024 --moves 7 --burn 40 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat c136_40.npz.stat.npz --quiet 1 --settle 0.55 > c136_30.log 2>&1
for r in 50 60 70 80; do bash again.sh 136 $r 10; done
for r in 80 70 60 50 40 30; do OWN=8192 ./finish.sh /home/user/lq/c136_$r.npz fcc_136_P_85_51_$r; done
