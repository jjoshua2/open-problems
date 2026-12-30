# m12.sh J2...: 12x12 cells: seed from q19, grow, sizes and final sweeps (saves to project files), no scoring
cd /home/claude/work/cyl; . /home/claude/work/venv/bin/activate; while pgrep -f "bash m8.sh" > /dev/null; do sleep 5; done
for j in "$@"; do o=s12_$j; [ -f $o.done ] && continue; [ -d $o ] || python seed.py 12 $j > $o.seed.log
NT=4 MEM=7 DUR=/mnt/project-files/cylinders/$o python cyl.py run J1J2/square_144_O_$j $o snake 650:1,800:1n,800:1,1100:1n,1100:2 > $o.log 2>&1 || { echo failed $j; exit 1; }; bash full25.sh 12 $j; rm -rf c_$o $o/scr; done
