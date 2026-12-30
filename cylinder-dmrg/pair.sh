# pair.sh L J2: research pair on the frozen verifier copy
cd /home/claude/work/cyl; . /home/claude/work/venv/bin/activate; export JAX_PLATFORMS=cpu; o=s$1_$2; I=square_$(( $1*$1 ))_O_$2
[ -d runs/$o ] && exit; (time python /home/claude/frozen/verify.py pair --instance-file /home/claude/pub/qmbl/data/J1J2/$I.json --mps J1J2-$I-sized.h5 --dir runs/$o) > runs/$o.log 2>&1; cp runs/$o.log runs/$o/; cp -r runs/$o /mnt/project-files/cylinders/pair_$o
