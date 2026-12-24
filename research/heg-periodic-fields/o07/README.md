# O-07: local-contrast and connected spin-axis diagnostics, equal budgets, several sizes and twists

Status: finished. See research-index log/2026-12-23-O-07-Hubbard.md.

- diag.py: response/order_check.py + response/distance.py generalized to any 2D cell/size/twist (minimum-image
  search over shifts -3..3; free reference = balanced PM plane-wave determinant of the same cell and twist).
  Validated identical (max diff 0) to the originals on 64e TRI half-twist samples.
- run_diag.py: evaluates a bank (stride 3, as the originals), chain jackknife.
- opt_nem.py: 64e elliptic-occupation 'nematic' state (competition family, deformation 0.36), O-04 budget
  (4 train [10,192,1050,5] + final [16,560,2800,6]) and O-04 seed rule.
- cell128.py / opt128.py: 128e nematic (closed elliptic shells checked at twists 10 and 11), O-04 128 budget.
- PM and stripe banks are O-04's equal-budget final banks (o04/banks in the O-04 worktree), not copied here.
- queue_diag.sh: sequential diagnostic queue (skips outputs that already exist).
- data/: diagnostic JSON/NPZ, optimization records, energy_compare64.json, energy_compare128_nematic32.json,
  summary_tables.txt (all distance bins plus the energy comparison).
- banks/: 64e nematic final banks raceN30-33.npy and 128e nematic rs 32 final banks raceLN32_0/1.npy.
