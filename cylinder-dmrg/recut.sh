# recut.sh J2 [TARGET] : new cut of the saved 1,100-multiplet 10x10 state, ranked per state, under the name t10_J2
cd /home/claude/work/cyl; . /home/claude/work/venv/bin/activate; j=$1; o=t10_$j; I=J1J2/square_100_O_$j
rm -rf c_$o; mkdir c_$o; cp -r s10_$j/ck s10_$j/state.json s10_$j/order.npy c_$o/; cp s10_$j.log $o.log
cp s10_$j.npz $o.npz; python alloc.py $I $o.npz ${2:-2060} > $o.alloc.log 2>&1
TRUNC=Reduced BONDS=$o.alloc-state.json NT=${NT:-4} MEM=5 SW2=2 SW=4 python cyl.py export $I c_$o pk_$o > $o.fit.log 2>&1
python pkcost.py $I pk_$o > $o.cost.log 2>&1; python build.py pk_$o J1J2-square_100_O_$j-t.h5 > $o.build.log 2>&1; rm -rf c_$o
cp -r pk_$o $o.*log $o.alloc-state.json /mnt/project-files/cylinders/; echo done > $o.done
