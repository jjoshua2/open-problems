#!/usr/bin/env bash
# Run from research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f ../banks/softbare114_30.npy ] || [ ! -f exchange/twist.so ] || [ ! -f return/native.cpp ];then bash exchange/replay.sh;fi
export PYTHONPATH=exchange:response
mkdir -p response/data
bash response/build.sh
systems='bf64_30:30 follow90:90 bare74_30:30 follow60:60 follow120:120 bf64_37:37 bare114_30:30'
python response/shape.py $systems crystal54_90:90 crystal64_30:30 bf64_20:20 bare74_40:40
python response/force.py $systems
python response/reduced.py $systems
python response/predict.py bare26_30:30 bare114_34:34 follow75:75 follow100:100 $systems
states='interpfluid64_32:32 interpcrystal64_32:32 dipfollow90:90 dipcrystal54_90:90 softbare74_30:30 softbare114_30:30 dipbf64_30:30 dipcrystal64_30:30 frozenfollow75:75 frozenfollow100:100'
python response/features.py $states dipbf64_37:37 auditfluid64_34:34
python response/engine.py $states
alts='interpfluid64_32:32 dipfollow90:90 interpcrystal64_32:32 dipcrystal54_90:90 softbare74_30:30 softbare114_30:30 dipbf64_30:30 dipcrystal64_30:30'
python response/alternate.py $alts
python response/compare.py $alts
python response/nearby.py
python response/recheck.py
python response/front.py
python response/parity.py
python response/replicate.py interpfluid64_32:32:96003200 softbare114_30:30:96011400 softbare74_30:30:96007400
python response/order_check.py alt2interpfluid64_32 localF31 alt2interpcrystal64_32 repeatinterpfluid64_32 localF34 localF33
python response/distance.py alt2interpfluid64_32 repeatinterpfluid64_32 localF31 localF33 localF34
python response/balance.py
python response/export.py
python response/tables.py
python response/check.py
