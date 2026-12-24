cd /workspace/x_sc54_dense/repo/research/x-sc54-dense-records
for rs in 0.5 1 2; do for s in from38 three3; do
  nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py ckpt/start54_${rs}_${s}.npz 54 $rs 0.05 201 128 20 uniform checks/start_${rs}_${s}.json > checks/start_${rs}_${s}.log 2>&1
  echo "$rs $s $(python3 -c "import json; d=json.load(open('checks/start_${rs}_${s}.json')); print(d['energy'], d['sd'], d['rhat'], d['acceptance'])")"
done; done
echo SCREEN_DONE
