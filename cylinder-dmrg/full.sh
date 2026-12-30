# full.sh L J2 : wait for the growth run, then spectrum, sizes, final sweeps, build (saves everything)
cd /home/claude/work/cyl; . /home/claude/work/venv/bin/activate; o=s$1_$2; I=J1J2/square_$(( $1*$1 ))_O_$2
while pgrep -f "cyl.py run $I $o" > /dev/null; do sleep 5; done
rm -rf c_$o; mkdir c_$o; cp -r $o/ck $o/state.json $o/order.npy c_$o/
NT=4 MEM=4 python spec.py $I c_$o $o.npz > $o.spec.log 2>&1; python alloc.py $I $o.npz ${3:-2070} > $o.alloc.log 2>&1
rm -rf c_$o/ex; TRUNC=Reduced BONDS=$o.alloc-state.json NT=4 MEM=5 SW2=2 SW=3 python cyl.py export $I c_$o pk_$o > $o.fit.log 2>&1
python build.py pk_$o J1J2-square_$(( $1*$1 ))_O_$2-sized.h5 > $o.build.log 2>&1; cp -r pk_$o $o.*log $o.alloc.json /mnt/project-files/cylinders/; python pkcost.py $I pk_$o > $o.cost.log 2>&1; cp $o.cost.log $o.alloc-state.json /mnt/project-files/cylinders/; echo done > $o.done
