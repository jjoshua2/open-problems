set -e
P=/workspace/scratch/11ceae138d77/p36_u6_ext36_ext52_author
python basis_peer.py >basis.log 2>&1
python exact_peer.py 6 6 18 ext36_ph "$P/ctrl/candidate.npz" ctrl-exact.json >ctrl.log 2>&1
python exact_peer.py 6 6 18 ext52_ph "$P/transfer/candidate.npz" transfer-exact.json >transfer.log 2>&1
