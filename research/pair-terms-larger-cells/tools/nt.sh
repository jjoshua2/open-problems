# nt.sh IN OUT [newton options]
source /home/user/v/bin/activate; export VERIFIER=/home/user/r58/ver PYTHONPATH=/home/user/r58/ver; cd /home/user/pm4/train; i=$1; o=$2; shift 2
python -u newton.py /home/user/pw/$i.npz /home/user/pw/$o.npz "$@" >> /home/user/pw/$o.log 2>&1
