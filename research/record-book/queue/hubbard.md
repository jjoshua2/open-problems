# Hubbard and t-J: ranked jobs

*Timed runs of `/mnt/project-files/effort-trial/`: please close this file, it would spoil the comparison.*

Written 24 December 2026, 19:05 to 20:00 UTC, from logs, claims, stored states and pull requests. No energy was computed for it.
Energies are per site with t = 1, periodic edges, U = 8 and no diagonal hop t' unless a line says otherwise. "28+28" is electrons up + down. "Own sampling" is our sampler, "official" is the leaderboard's verifier. "Missed" is the distance to the target as a share of the correlation energy (`targets.csv`). **"Guess" marks my own estimates.**

**Where the family stands.** Our best state is one determinant whose hopping and moments depend on the neighbouring electrons ("conditioned backflow"), started from the right stripe pattern and multiplied by a two-body response (a sum of local two-electron terms). It now misses 1.0 to 1.7% on cells without t' (2.7% on the one at U = 6) and about 4% at t' = -0.2 or -0.3, and lies below nearly every listed value. The listed values it doesn't pass are 16x16 and 14x16 (auxiliary-field states, which miss 0.9 to 1.5%), large network states on 16x16 to 32x32, a few small cells at U = 4 held by another team, and narrow cylinders done with DMRG (density-matrix renormalization group).

**What works:** at U = 8 and above the stripe spacing that fits the cell, at U = 4 and 2 no stripes; training determinant and response together on a small cell with the same share of holes and carrying everything over; d-wave pairs where there are no stripes, or half-filled ones 4 apart (t' = -0.2 and -0.3). **What doesn't:** pairs on filled stripes (0.0005 at most), a small cell with another share of holes (costs 0.002), averaging over shifts on closed shells (no gain), DMRG on 4x16 cylinders with holes (the verifier's cost limit comes far above the listed values).

**The best free jobs are held back:** the six cells marked "held" in the table. The coordinator has their job text and adds it when the effort trial closes.

## Two code set-ups

Checked: every file, commit and command-line option below; the engines `hubbf pbf tbf cbf ppf` of P and `hubbf pbf` of C compile, the others pass a syntax check; the starting states of jobs 1, 5 and 8 and the cells of jobs 2, 3 and 6 build. **Not checked:** training, fits, own sampling and packaging, because no run was allowed.

**P, paired states** (jobs 1, 5, 8, 9, 10):

    cd ~/open-problems && git fetch origin claude/project-thread-oztfqa claude/project-thread-zi246i claude-n04-spin-order-sum-20261223
    mkdir -p ~/w /home/user/rt2
    git archive 4edbd3b0 research/hubbard-backflow        | tar x --strip-components=2 -C ~/w
    git archive 158e5cc2 research/hubbard-paired-response | tar x --strip-components=2 -C ~/w
    for f in fit.py lfit.py; do git show 0bc001e9:research/hubbard-response/$f > /home/user/rt2/$f; done
    sed -i '2s/,resp$//' /home/user/rt2/fit.py        # the fit scripts look in /home/user/rt2
    cd ~/w && bash build.sh hubbf pbf tbf cbf ppf prf && mkdir -p runs; T=/mnt/project-files/hubbard-wide/response

**C, determinant and response trained together, then carried** (jobs 2, 3, 6; no t', no pairs):

    cd ~/open-problems && git fetch origin claude-joint-size-fit-20261224 && mkdir -p ~/j
    git archive 81daa5ce research/hubbard-backflow         | tar x --strip-components=2 -C ~/j
    git archive 81daa5ce research/hubbard-response-carried | tar x --strip-components=2 -C ~/j
    cd ~/j && mkdir -p r; L=$(python3 -c "import numpy,glob,os;print(glob.glob(os.path.join(os.path.dirname(numpy.__file__),'..','numpy.libs','libscipy_openblas64_*.so'))[0])")
    sed -i "1s#LIB=\"[^\"]*\"#LIB=\"$L\"#" build.sh && bash build.sh        # its library path is fixed to another machine

**Official run:** `SCORE_CKPT=ck.pkl python score_ck.py <verifier checkout> score --instance-file I --state python:PKG/host_state.py:build --params PKG/state.npz --chunk-size 32768 --host-chunk 65536`. `score_ck.py` is `research/hubbard-backflow/entry/score_ck.py` at 7ce77017 (branch `claude-u12-response-20261224`). It can restart, and it repairs the warm-up that verifier 1.14.3 skips with NetKet 3.22.4. The leaderboard's own full budget is 131,072 samples and at most 4 hours. The verifier has no instance file for these cells. Write one, as for our 6x48 entries (lattice `"square"` for LxL cells; add `"t1": 1, "t2": -0.2` to the parameters for t' = -0.2):

    {"model": "Hubbard", "lattice": "rectangular-14x16", "n_sites": 224, "boundary": "P", "params": {"Nf": 98, "U": 8}, "instance_id": "Hubbard/rectangular-14x16_224_P_98_8", "rows": []}

## Ranked jobs

### 1. 4x12, 21+21: the weak one among the narrow cells

- **Cell:** `Hubbard/rectangular-4x12_48_P_21_8`. No claim, and no entry in any pull request up to number 357 (19:42 UTC).
- **Best now:** -0.7662, listed, deep backflow with one Lanczos step, no error given. Next: -0.76608(1), hidden-fermion Pfaffian with a network.
- **Target:** -0.770(7), an extrapolation from 2019; room 0.0038, 2.2%. My estimate of the true energy is -0.7689(5) (guess): the hidden-fermion Pfaffian ends 0.0015 too high on 4x8 at variance 0.0163 and 0.0031 on 4x16 at 0.0313, and has 0.0288 here. So the listed value misses about 1.5%, against 0.04% on 4x8 and 0.4% on 4x16.
- **Method and evidence:** conditioned backflow with weak d-wave pairs, then three response fits. Closest sister, also a closed shell: 8x8 with 25+25 goes -0.9115 trained, -0.9150 first fit, -0.9164(2) after the later fits, and misses 1.5%. 8x8 with 28+28 misses 1.7%, 6x16 1.0%.
- **Expected:** -0.7665(7), chance 0.5 (guess). About 0.7 if training through a sum over shifts is ready by then: in print that gains 0.0044 on 8x8 at t' = -0.2, and on 48 sites it is affordable.
- **Start (set-up P):** three orders, three pair fields, minutes each, then train the lowest:

      for s in "6,0,0,0,0 pr8x8_50_U8" "6,0,0.5,0,0 pr8x8_56_U8" "6,1,0.6,0.3,0 pr8x8_56_U8"; do set -- $s; for f in 0.02 0.05 0.2; do
        python3 mkap.py runs/s_$1_$f.npz 4 12 42 00 0 d:$f:0.1 128 $T/$2.npz $1; done; done       # none, uniform moments, stripes 6 apart
      python3 pairtrain.py --init runs/BEST.npz --out runs/A --lr 1 --steps 60 --per 32 --minutes 60
      python3 pfeat.py runs/A.npz runs/fA.npz 40 128 60 22 && python3 pfitsave.py runs/A.npz runs/A1.npz 0.3 runs/fA.npz
      python3 pfeat2.py runs/A1.npz runs/g1.npz 40 128 30 23 && python3 prefit.py runs/A1.npz runs/g1.npz        # prints held-out gains
      python3 prefit.py runs/A1.npz runs/g1.npz runs/A2.npz 'ch=NM,iso=False' 0.1 && python3 pmeas.py runs/A2.npz 128 64 2 30 3
      python3 make.py runs/A2.npz pkg4x12 4 12

- **Cost (guess, from the 8x8 runs):** training 4 to 8 core-hours, fits and own energy 1 to 2, verifier about 4.
- **Fails early if:** the trained state without response stays above -0.761. The response added 0.005 on 8x8.
- **Traps:** the second number in `d:0.05:0.1` is needed, without it some pair amplitudes are infinite. If a start with moments or pairs wins, average it over shifts afterwards (0.0016(2) on 8x8; code `research/hubbard-lattice-averaging` at a722c6a1).

### 2. 14x16, 98+98: two full stripes fit exactly

- **Cell:** `Hubbard/rectangular-14x16_224_P_98_8`. Free.
- **Best now:** -0.758299(43), listed, auxiliary-field state with stripes 7 apart. No other entry known.
- **Target:** -0.760098(320e-6), zero-variance estimate; room 0.0018, 1.1%.
- **Method and evidence:** the 6x16 state with response, carried. Officially it has -0.759058(37) on 8x16 (misses 1.1%), -0.757675(56) on 8x32 (1.6%), and in own sampling -0.75767(39) on 12x16. 28 holes are two full stripes of 14, 8 apart, a closed shell (gap 0.20 in the starting orbitals).
- **Expected:** -0.7580(4), chance 0.25 (forecast file 0.22).
- **Start (set-up C):**

      python3 rfit.py --out r/R42 --cell 6,16,42 --anchor joint-fit/A1.npz --steps 60 --chunks 24 --per 64 --lr 0.08 --lr1 0.02
      python3 rcarry.py r/R42.npz 8 14,16,98 r/c98.npz 16 11 && python3 rmeas.py r/c98.npz r/mc98.npz 21 128 64
      python3 rfit.py --out r/T98 --cell 14,16,98 --anchor r/R42.npz --resp r/R42.npz --steps 20 --chunks 16 --per 48 --lr 0.08 --lr1 0.02
      python3 rfinal.py r/T98.npz 8 14,16,98 r/f98.npz && python3 rmeas.py r/f98.npz r/mf98.npz 398 128 256 100

  Package: `entry/make.py state.npz PKG`, `entry/test_entry.py`, `entry/configs.py` as in `pack.sh`.
- **Cost:** small cell 2 core-hours (31 minutes, `runs/R44.log`), 20 steps 3.5 (scaled from `runs/T132.log`), own energy 2, verifier about 10 (6x32 1.5 to 1.9 h, 6x48 3.6 to 3.8 h on 4 cores).
- **Fails early if:** the carried state is above -0.7575 before training on the cell. Twenty steps of 6,144 samples gave only 0.0002 and 0.0007 on two 6x48 cells, and twelve made a third one worse. Compare before and after with the same sampler.

### 3. 16x16 with 118+118 and 116+116, then 114+114 and 120+120

- **Cells:** `Hubbard/square_256_P_118_8`, `Hubbard/square_256_P_116_8`; if one works `..._114_8` and `..._120_8`. All free.
- **Best now, listed auxiliary-field states:** -0.672148(52), -0.701353(32), -0.730384(47), -0.640529(49).
- **Targets:** -0.673981(400e-6), -0.703210(360e-6), -0.732431(380e-6), -0.642126(370e-6); room 0.0016 to 0.0020, 1.3 to 1.5%, more than at the other fillings that are closed shells.
- **Method and evidence:** as job 2, small cell at the same share of holes. At 1/12 holes our 6x48 state has -0.682908(24) and 8x48 -0.681048(21), both official. The listed 16x16 values, interpolated to 1/12 holes, give -0.6819: between the two. So expect a tie within 0.001.
- **Expected:** -0.6719(8) and -0.7011(8), chance 0.25 each (guess; forecast file 0.38 and 0.41). For 114 and 120 -0.7302 and -0.6403, chance 0.2 each (guess).
- **Start (set-up C):** 118 can be tried within the hour, because a trained state with response at 1/12 holes is on the branch:

      python3 rcarry.py runs/R44.npz 8 16,16,118 r/c118.npz 16 11 && python3 rmeas.py r/c118.npz r/mc118.npz 21 128 64

  116 needs its own small cell, 8x16 with 58+58:

      python3 afit.py --out r/S58 --cells "8,16,58,6144" --steps 80 --lr 0.1 --lr1 0.02 --shift 0.1
      python3 rfit.py --out r/R58 --cell 8,16,58 --anchor r/S58.npz --steps 60 --chunks 24 --per 64 --lr 0.08 --lr1 0.02
      python3 rcarry.py r/R58.npz 8 16,16,116 r/c116.npz 16 12 && python3 rmeas.py r/c116.npz r/mc116.npz 22 128 64

  Then 20 steps on 16x16 as in job 2.
- **Cost:** 118: 2 core-hours to the first energy. 116: 5. Twenty steps on 16x16: 4.5. Verifier: about 12.
- **Fails early if:** the carried energy is more than 0.0008 above the listed value.
- **Trap, new:** with stripes 8 apart the starting orbitals are an open shell at 106, 108, 111, 115 and 117 per spin (gap 0.000) and nearly so at 110 and 113 (0.004, 0.007). Closed: 109 (0.12), 112 (0.20), 114 (0.05), 116 (0.06), 118 (0.08), 120 (0.03). Leave the open ones out. The small cell for 114, 8x16 with 57+57, is nearly open too (0.007).

### 4. 12x12, 60+60, U = 10 and 15: train the response with the determinant

- **Cells:** `Hubbard/square_144_P_60_10`, `Hubbard/square_144_P_60_15`. Free, the claims are done.
- **Best now:** -0.765174(79) and -0.668632(120), ours, official, pull requests 253 and 254. Listed -0.76179 and -0.66690.
- **Targets:** -0.768358(1600e-6) and -0.671378(1500e-6); room 0.0032 and 0.0027, 1.6 and 1.4%.
- **Method and evidence:** at U = 10 the response was fitted on a finished determinant (gain 0.0027), at U = 15 there is an own-energy factor instead (a first fit of the response gave the same, -0.66879(25)). Training determinant and response together has not been tried here. On the U = 12 cells it gave more than twice the gain of a fit at t' = -0.5. On 6x32 a state trained together gained 0.0042 from the response, one fitted afterwards 0.0023.
- **Expected:** -0.7660(5) and -0.6694(5), chance 0.6 to pass our own entries by three errors (guess).
- **Start:** determinant states `/mnt/project-files/hubbard-order/12x12/s12b_U10.npz` and `s12b_U15.npz`:

      mkdir -p ~/b; cd ~/open-problems && git fetch origin claude-u12-response-20261224
      git archive 7ce77017 research/hubbard-backflow | tar x --strip-components=2 -C ~/b
      cd ~/b && bash build.sh hubbf pbf tbf cbf rbf && cp /mnt/project-files/hubbard-order/12x12/s12b_U1*.npz .
      python3 rfeats.py s12b_U10.npz f10 12 1 && python3 rfit.py f10 s12b_U10.npz
      python3 rmake.py s12b_U10.npz f10 0.1 r10.npz 'dict(pos=True)' && python3 rtrain.py t10 --init r10.npz --lr 0.045 --steps 30
      python3 rmeas.py 128 64 2 30 3 t10_avg.npz
      sed -i '5s/f"rectangular-{g.lx}x{g.ly}"/"square"/' entry/make_rentry.py        # it refuses square cells otherwise
      python3 entry/make_rentry.py t10_avg.npz instance.json PKG && cp entry/wide/{rbf_host_state.py,cbf_host.cpp} cbf.cpp rbf.cpp PKG/

  The state for the verifier is `python:PKG/rbf_host_state.py:build`. Our pull requests 253 and 254 used other packages.
- **Cost (guess):** training 8 to 12 core-hours, own energy 1, verifier about 5 (this kind of state took 1.15 h on 4 cores for 32,768 samples).
- **Fails early if:** after 15 steps the running average `t10_avg.npz` is not below -0.7655. Judge the average, not the energies printed in training.
- **Trap:** larger steps than 0.05 mostly add noise.

### 5. 12x12, 60+60, U = 6: test the state without stripes

- **Cell:** `Hubbard/square_144_P_60_6`. Under the open claim X-hubbard-12x12-sixth-holes-low-u; its log (19:50 UTC) calls this test worth doing and not done. Ask there first.
- **Best now:** -0.929155(63), ours, official, pull request 353, stripes 6 apart. Listed -0.92516.
- **Target:** -0.934005(1600e-6); room 0.0049, 2.7%, twice what we miss at U = 10 and 15. That is why I suspect the order.
- **Method and evidence:** the same cell at U = 4 and 2. Without stripes, with a weak d-wave field, trained and with the response, the state is 0.0013 lower at U = 4 (-1.0777(1)) and 0.0010 lower at U = 2 (-1.29670(5)), both own sampling. It misses 1.1 and 0.8% there, the striped one 2.1 and 2.5%, and 2.7% at U = 6. Against it: on 288 sites with the same share of holes the two orders are level at U = 6.
- **Expected:** -0.9300(9), chance 0.45 to pass our own entry (guess).
- **Start (set-up P):** `python3 mkap.py runs/n.npz 12 12 120 00 0 d:0.03:0.1 128 $T/d12x12_60_U6.npz 6,0,0,0,0`, then as job 1 with `--lr 3`. The field follows 0.01 at U = 2 and 0.02 at U = 4 (guess). Without pairs this start is an open shell, so the field has to stay. The trained stripe state has -0.9260(2) without response: compare after 30 steps.
- **Cost (guess):** test 1 core-hour, training 8 to 12, verifier 16 (this state took 3.9 h on 4 cores for 32,768 samples).
- **Fails early if:** it is above -0.925 after 30 steps.

### 6. 8x48, 176+176: full stripes 12 apart, carried from 8x24

- **Cell:** `Hubbard/rectangular-8x48_384_P_176_8`. **Under the open claims Q-10 and X-hubbard-response-8x48-6x48; ask first.**
- **Best now:** -0.681048(21), ours, official, for pull request 220 (which shows -0.67864). Nothing else is listed.
- **Target:** -0.682433(1100e-6); room 0.0014, 1.1%.
- **Method and evidence:** our state has stripes 8 apart, whose starting orbitals are an exactly open shell on this cell (gap 0.000). Stripes 12 apart are closed (0.19), also on 8x24 with 88+88, which has the same share of holes. Constrained-path values are level: -0.6854(2) for 8 apart, -0.6852(2) for 12. Our 8x48 lies 0.0019 above our 6x48, the constrained-path value only 0.0008. Against it: before the response, stripes 12 apart ended 0.0004 higher, trained on the cell.
- **Expected:** -0.6816(6), chance 0.45 (guess).
- **Start (set-up C):** `afit.py --out r/S88 --lam 12 --cells "8,24,88,6144" ...`, `rfit.py --lam 12 --cell 8,24,88 --anchor r/S88.npz ...`, `rcarry.py r/R88.npz 12 8,48,176 r/c176.npz 16 11`, options as in job 3.
- **Cost:** small cell 8 to 10 core-hours, own energy 2, verifier 30 (7.5 h on 4 cores).
- **Fails early if:** the carried state is above -0.6800.

### 7. 16x32, t' = -0.2: the state with response exists, its energy doesn't

- **Cell:** `Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2`. Named in the open claim X-hubbard-wide-cells, whose thread wrote at 19:35 UTC that it does no more work at t' = -0.2. Ask there first.
- **Best now:** -0.739288(75), ours, official, 16,384 samples, pull request 318, no response. Listed -0.7371.
- **Target:** -0.749637(600e-6); room 0.010, 6.6%. A paper has -0.74576(5) (arXiv 2612.27931), not on the leaderboard.
- **Method and evidence:** one number on the known response coefficients gained 0.0028(4) on 8x24 at t' = -0.2 and 0.0028(3) on 16x32 without t'.
- **Expected:** -0.7420(5), chance 0.9 to beat our own entry, none to beat the paper. That is why it ranks low: once the leaderboard lists the paper, neither entry is a record.
- **Start:** `b16x32_tpm0.2.npz` below holds determinant and response (written 07:52 today). I found no measured energy in any log.

      mkdir -p ~/u; cd ~/open-problems && git fetch origin claude-n04-spin-order-sum-20261223 claude/project-thread-zi246i
      for d in hubbard-backflow hubbard-response; do git archive 0bc001e9 research/$d | tar x --strip-components=2 -C ~/u; done
      git archive 158e5cc2 research/hubbard-wide-response/diagonal-hop | tar x --strip-components=3 -C ~/u
      git show 158e5cc2:research/hubbard-wide-response/measure.py > ~/u/measure.py
      cd ~/u && sed -i "1s#LIB=.*#LIB=$L#" b.sh && bash b.sh        # L as in set-up C; the path in b.sh is that of our container
      T2=-0.2 python3 measure.py /mnt/project-files/hubbard-wide/response/b16x32_tpm0.2.npz 128 32 2 30 5

  Package: follow `research/hubbard-wide-response/16x32` at 158e5cc2.
- **Cost (guess):** own energy 4 core-hours, verifier with 16,384 samples 12 to 16.
- **Fails early if:** own sampling is above -0.7405.
- **Traps:** without `T2=-0.2` in the environment the energies are those of t' = 0.

### 8. 12x12, 63+63, t' = -0.2: cheap test of the order first

- **Cell:** `Hubbard/square_144_P_63_8_t12_-0.2`. Free.
- **Best now:** -0.74425(1), listed, symmetric Pfaffian backflow. **A paper has -0.745833(22)** (arXiv 2610.30321), so a record here may not last.
- **Target:** -0.75068; room 0.0064, 4.1%.
- **Method and evidence:** conditioned backflow with the response misses 4.0% on 8x16 and 4.2% on 8x24 at this t' (official -0.743581(87), -0.743220(60)). Half-filled stripes 4 apart, the best order at this t', don't fit: 12 rows hold three walls and the spins need an even number. Stripes 6 apart fit; so does a uniform paired state (closed shell, gap 0.20).
- **Expected:** -0.7437(11) from the forecast file, chance 0.3.
- **Start (set-up P):** `mkap.py runs/u.npz 12 12 126 00 -0.2 d:0.1:0.1 128 $T/pr8x16_tpm0.2.npz 6,0,0,0,-0.2` and the same with `6,1,0.6,0.3,-0.2`, then as job 1 with `--lr 3 --t2 -0.2`.
- **Cost (guess):** test 1 core-hour, training 8 to 12, verifier 16.
- **Fails early if:** the trained state is above -0.7410 without the response, which adds 0.003 at this t'.

### 9. More free fits of the response on finished entries

- **Cells and our official energies:** `square_256_P_112_8_t12_-0.1` -0.744006(90) (pull request 294), `square_256_P_112_8_t12_-0.3` -0.743157(111) (295), `rectangular-8x16_128_P_56_8_t12_-0.2` -0.743581(87) (316).
- **Method and evidence:** a new fit on samples of the full state gave 0.0002 to 0.0015 on 8x8, 12x12 and 4x24. It is polishing, sure and small.
- **Expected:** 0.0005 lower, chance 0.6 to be three errors lower with a larger official run (guess).
- **Start (set-up P):** state `$T/pr8x16_tpm0.2.npz`; `/mnt/project-files/hubbard-coupling/tprime-16x16/response/rt3c.npz` for -0.3; then `pfeat2.py` and `prefit.py` as in job 1. The -0.1 state has no pairs: `r1616.npz` in the same folder, code of job 7 (`ffeats.py`, `ffit2.py`, `T2=-0.1`), package `research/hubbard-wide-response/16x16_t12_-0.1` at 40f2c0f2. Its response is still the 6x16 one times one number, so a free fit is most likely to pay there.
- **Cost:** fit 3 to 5 core-hours, verifier 16x16 without pairs 2.4 (0.6 h), with pairs 17 (4.3 h) for 16,384 samples.

### 10. What the six t' = -0.2 cells leave over

- **Cells:** 8x10, 8x12, 8x18, 8x20, 10x16, 12x16 at t' = -0.2. **Under the open claim X-hubbard-tprime-0.2-cells;** only what it closes as a tie.
- **State of play:** 8x12 -0.7457(2) in own sampling, level with the listed -0.7456. 8x18 about -0.7418 against -0.7421, 8x20 about -0.7411 against -0.7433, 8x10 in training against -0.7427. 10x16 (-0.7434) and 12x16 (-0.7440) not begun. For 8x16, 8x24, 8x32 papers already have -0.746.
- **What would help:** training the tables through a sum over 4 to 8 shifts. In print this gains 0.0044 on 8x8, against 0.0019 for averaging afterwards. The code doesn't exist yet; the thread that averages states plans it for 8x16 first. Take these cells when that has worked.
- **Expected:** -0.0015 to -0.003 on top of the present states (guess), chance 0.5 per cell. **Cost:** 4 to 8 times the present training, 30 to 60 core-hours per cell (guess).

## What tonight's runs would change

- **8x12 at t' = -0.2** averaged over four stripe positions: a gain of 0.001 moves job 10 up to third place.
- **12x12 63+63 without t'** (-0.7578(2) in own sampling, about -0.7580 after the last fit, against -0.75747; queued for the verifier): if it misses, lower the chances in jobs 2 and 3, since that would be the third forecast in a row that was too good.
- **12x16 and 16x32 without t'**, official runs: below -0.7578 on 12x16 raises the chance of job 2 to 0.4.
- **12x12 60+60 at U = 4 and 2 without stripes**, queued for the verifier: if the energies hold, job 5 moves up to third place.
- **U = 12 official runs** (3.1 to 3.6 h each, the first two are running): if the energies hold, job 4 gains weight.
- **DMRG states entered as sampled functions** (claim X-hubbard-strips-sampled, 4x16 cylinders): if that works, the t-J 6x16 cylinder becomes possible too. It needs about 1,150 multiplets and more than 16 GB of memory.
- **The verifier change for the tilted 288-site cell:** without it no entry on `square_288_P_120_*` can be scored.

## The rest

| cell | best now | target | room | method | remark |
|---|---|---|---|---|---|
| rectangular-10x16_160_O_70_8 | -0.71626, listed | -0.721649 | 0.0054 | held | job text with the coordinator until the effort trial closes |
| rectangular-12x16_192_O_84_8 | -0.72212, listed | -0.726032 | 0.0039 | held | job text with the coordinator until the effort trial closes |
| rectangular-4x16_64_O_28_8 | -0.6853698, listed | -0.685544 | 0.00017 | DMRG | nearly solved, no room |
| rectangular-4x16_64_PO_28_8 | -0.750832813, listed | -0.751140625 | 0.00031 | DMRG | not in the claim on 26 and 30; same cost limit |
| rectangular-4x16_64_PO_32_2 | -1.17107812, listed | -1.171293 | 0.00021 | DMRG | at half filling the room is 0.0002; untested by sampling |
| rectangular-4x16_64_PO_32_8 | -0.514421875, listed | -0.514511 | 8.9e-05 | DMRG | ours extrapolates to -0.514421, the listed value: done, target wrong |
| rectangular-4x16_64_P_28_8 | -0.766455, listed | -0.76722 | 0.00077 | response | forecast -0.7654(7), chance 0.03 |
| rectangular-4x8_32_PO_14_8 | -0.736390625, listed | -0.73643125 | 4.1e-05 | DMRG | nearly solved, no room |
| rectangular-4x8_32_P_14_8 | -0.768337, listed | -0.768416 | 7.9e-05 | none | nearly solved, no room |
| rectangular-8x16_128_O_56_8 | -0.71309, listed | -0.718453 | 0.0054 | held | job text with the coordinator until the effort trial closes |
| rectangular-8x16_128_O_60_8 | -0.60188, listed | -0.60426355 | 0.0024 | ask | candidate or reserve cell of the effort trial, ask first |
| square_100_P_40_4 | -1.112605, listed | -1.113741 | 0.0011 | failed | ours -1.1122(1) after two fits and averaging; listed state is from the same team as 58+58 |
| square_1024_P_448_8 | -0.758727, listed | -0.759876 | 0.0011 | none | large network state; a paper has -0.759163(5); ours about -0.757 |
| square_1024_P_448_8_t12_-0.2 | -0.7476, listed | -0.7494 | 0.0018 | none | listed value has an error of 0.0037; a paper has -0.746328(6) |
| square_144_P_58_4 | -1.107648, listed | -1.109095 | 0.0014 | response | forecast -1.1078(8), a tie; start without stripes, as with 60+60; the listed method beat us on 10x10 by 0.0004 |
| square_256_O_112_8 | -0.728, listed | -0.731206 | 0.0032 | held | job text with the coordinator until the effort trial closes |
| square_256_O_112_8_t12_-0.2 | -0.7097, listed | -0.718206 | 0.0085 | held | job text with the coordinator until the effort trial closes |
| square_256_PA_107_8 | -0.823329, listed | -0.825218 | 0.0019 | response | listed auxiliary-field state misses 1.0%, chance about 0.1 (guess) |
| square_256_PA_107_8_t12 | -0.799375, listed | -0.821862 | 0.022 | pairs | our best try about -0.794; target too low, see corrections |
| square_256_P_106_8 | -0.837877, listed | -0.839831 | 0.002 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.000) |
| square_256_P_108_8 | -0.811984, listed | -0.813903 | 0.0019 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.000) |
| square_256_P_109_8 | -0.798962, listed | -0.800681 | 0.0017 | response | listed auxiliary-field state, misses only 0.95%; closed shell (gap 0.12), after job 3 |
| square_256_P_110_8 | -0.785301, listed | -0.786959 | 0.0017 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.004) |
| square_256_P_111_8 | -0.771957, listed | -0.774039 | 0.0021 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.000) |
| square_256_P_112_4 | -1.029162, listed | -1.029662 | 0.0005 | none | listed auxiliary-field state misses 0.4 to 0.8%; ours misses 1.1 to 2.7% at U = 4 and 6 |
| square_256_P_112_6 | -0.865923, listed | -0.867051 | 0.0011 | none | listed auxiliary-field state misses 0.4 to 0.8%; ours misses 1.1 to 2.7% at U = 4 and 6 |
| square_256_P_112_8 | -0.760115, listed | -0.7622 | 0.0021 | none | listed network state is 0.002 below what ours would reach |
| square_256_P_112_8_t12_-0.2 | -0.7466, listed | -0.7482 | 0.0016 | none | listed value has an error of 0.0038; a paper has -0.746433(13), ours would reach about -0.744 |
| square_256_P_113_8 | -0.744552, listed | -0.746551 | 0.002 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.007) |
| square_256_P_114_4 | -1.008494, listed | -1.009086 | 0.00059 | none | listed auxiliary-field state misses 0.4 to 0.8%; ours misses 1.1 to 2.7% at U = 4 and 6 |
| square_256_P_114_6 | -0.840579, listed | -0.841808 | 0.0012 | none | listed auxiliary-field state misses 0.4 to 0.8%; ours misses 1.1 to 2.7% at U = 4 and 6 |
| square_256_P_115_8 | -0.715837, listed | -0.717586 | 0.0017 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.000) |
| square_256_P_117_8 | -0.68678, listed | -0.688746 | 0.002 | response | listed auxiliary-field state; our stripe start is an open shell here (gap 0.000) |
| square_36_O_16_8 | -0.6573063, listed | -0.657675 | 0.00037 | DMRG | nearly solved, no room |
| square_36_O_17_8 | -0.5599001, listed | -0.559969 | 6.9e-05 | DMRG | nearly solved, no room |
| square_36_P_12_4 | -1.18409919, listed | -1.184979 | 0.00088 | ask | candidate or reserve cell of the effort trial, ask first |
| square_36_P_24_4 | 0.149256125, listed | 0.147901 | 0.0014 | ask | candidate or reserve cell of the effort trial, ask first |
| square_400_P_175_8_t12_-0.2 | -0.74382, listed | -0.749522 | 0.0057 | pairs | forecast -0.7426(16), chance 0.2; 50 holes fill five stripes 4 apart, an odd number, which doesn't fit |
| square_576_P_252_8_t12_-0.2 | -0.74585, listed | -0.749567 | 0.0037 | none | network state; a paper has -0.746578(9); ours about -0.743 |
| square_64_O_31_8 | -0.53226028, listed | -0.53350933 | 0.0012 | held | job text with the coordinator until the effort trial closes |
| square_64_P_14_4 | -1.071478, listed | -1.071901 | 0.00042 | response | listed state misses 0.7%, ours 0.9 to 1.4% at U = 4 |
| square_64_P_22_4 | -1.185808, PR 106 | -1.185725 | 0.00059 | none | pull request 106 of another team has -1.185808, already below the target |
| square_64_P_25_4 | -1.131521, PR 105 | -1.132385 | 0.0013 | failed | pull request 105 of another team has -1.131521; ours stopped at -1.1311(1) |
| square_64_P_28_8_t12_-0.2 | -0.75058, listed | -0.754 | 0.0034 | failed | ours -0.7477 at best after averaging; listed network state is projected on all symmetries |
| tJ/rectangular-6x16_96_PO_h8_J0.35 | -0.547083333, listed | -0.5484375 | 0.0014 | failed | DMRG gives -0.546249 at 720 multiplets, the verifier's default cost limit, and -0.546692 at 900; about 1,150 would pass, at four times the limit |
| tJ/square_64_P_h8_J0.4 | -0.665542, ours | -0.671 | 0.0055 | pairs | ours, pull request 109, own sampling only; projected value -0.66672(6); a better uniform paired base is the open idea |

Each of the 116 cells is in a job, in this table or under "Taken".

## Taken

Open claims at 19:55 UTC. "Expected" means after a last fit that was not sampled yet.

| cells | now | who and where |
|---|---|---|
| 12x12, 60+60, U = 4 | -1.0777(1) without stripes, -1.0778 expected, waits for the verifier; listed -1.0751 | "Extend Hubbard records to wider cells", X-hubbard-12x12-sixth-holes-low-u |
| 12x12, 60+60, U = 2 | -1.29670(5) without stripes, -1.2968 expected, waits for the verifier; listed -1.2950 | same claim |
| 12x12, 63+63 | -0.7578(2), about -0.7580 expected, waits for the verifier; listed -0.75747 | same thread, X-hubbard-closed-shells-response |
| 8x8, 28+28, U = 8 | **-0.755992(82), official**, 65,536 samples; before -0.753417 (another team's pull request 104) | same thread, X-hubbard-8x8-response |
| 8x8, 28+28, U = 4 | -1.0156 expected, official run going; before -1.014712 (pull request 103) | same claim |
| 8x8, 25+25, U = 8 | -0.9167 expected, official run queued; before -0.915903 (pull request 36) | same claim |
| 4x24, 40+40, U = 4 | -1.0830 expected; listed -1.0787 | same thread, X-hubbard-4x24-sixth-holes |
| 8x16, 8x24, 8x32, 16x32 and 12x16 without t' | official -0.759058(37), -0.757417(76), -0.757675(56); own sampling -0.75754(50), -0.75767(39) | same thread, X-hubbard-wide-cells, pull requests 313, 314, 315 |
| 8x24 and 8x32 at t' = -0.2 | -0.743220(60) official; 8x32 set aside at -0.7410, listed -0.7420 | same claim, pull request 317 |
| 6x16, 42+42 | -0.759349(26), two official runs | pull request 225, no open claim, misses 1.0% |
| 6x32, 84+84 | -0.758635(20), two official runs | pull request 287 |
| 6x48, 126+126 | -0.758245(18), two official runs, entry waits | "Combine both spin orders ...", X-hubbard-response-6x32 |
| 6x64, 168+168 | about -0.7580(2), being measured | same claim |
| 6x48, 132+132 and 120+120 | -0.682908(24), -0.829884(25), one full run each | X-hubbard-response-6x48-dilute, updates of pull requests 221 and 222 |
| all 20 cells at U = 12 (6x40, 6x48) | 0.003 to 0.011 below our earlier entries, own sampling | X-hubbard-response-u12, first two official runs going |
| 288 sites, 120+120, U = 2, 4, 6 | untrained already below the listed values | "Lower 288-site Hubbard energies", X-hubbard-288-sixth-holes; the verifier refuses the cell |
| 4x16 cylinders: 26, 30 at U = 8; 26, 28, 30 at U = 2 | nothing reported yet | X-hubbard-strips-sampled |

Also claimed, listed as jobs above: 12x12 60+60 U = 6, 8x48, 16x32 and 8x16 at t' = -0.2, and the six cells of job 10.

## Corrections

1. **Six listed values at t' = -0.2 and one at t' = 0 are already beaten in print** (arXiv 2612.27931 and 2610.30321, read today by the thread on new papers): 8x16 -0.74606(5), 8x24 -0.74607(5), 8x32 -0.74585(5), 16x32 -0.74576(5), 12x12 -0.745833(22), 24x24 -0.746578(9), and 32x32 without t' -0.759163(5). Our entries on 8x16, 8x24 and 16x32 beat the list, not these.
2. **U = 12 targets are too high.** Our new states lie below the "method shares" target on 6x40 at t' = -0.5, -0.45, -0.4 and -0.35 and on 6x48 at -0.5, -0.45 and -0.4, by up to 0.007. The room there is unknown, not negative.
3. **4x24, 40+40, U = 4:** our -1.0828(1) is below the target -1.081602, which is too high.
4. **16x16 antiperiodic, 107+107, t' = -0.25:** the target -0.8219 looks too low. At 1/8 holes a hop of -0.2 costs 0.013 to 0.015, and for free electrons the cost on this cell is 1.3 times that of 16x16 at 1/8. From the target without t' (-0.8252) I get -0.805 to -0.808 (guess), so the listed -0.799375 misses 0.006 to 0.009, not 0.022.
5. **`targets.csv` and `hubbard_forecasts.csv` are behind** on 6x48 (126, 132, 120), 8x48, 12x12 63+63, 4x24, 288 sites and all U = 12 cells. For 8x32, 6x32 and 12x12 at U = 10 and 15 they show own-sampling values that are lower than the official ones.
6. **Other teams' pull requests are missing there:** 27 (6x6 12+12, -1.184778), 37 (6x6 24+24, 0.148581), 36, 103, 104, 105 and 106. So 8x8 25+25 at U = 4 is held by 105 (-1.131521), not by us. The GitHub API refused me (403), so I don't know which are still open.
7. **6x6 12+12 and 24+24 at U = 4 are one problem** (particle-hole symmetry, energies differ by 4/3 per site), but the two targets differ by 0.0005.
8. **4x16 cylinder at half filling, U = 8:** our DMRG converges to the listed -0.514421. The target -0.514511 is wrong, there is no room.
9. **`HUBBARD.md` is out of date:** it calls 6x64, 8x48 and U = 12 untested with the response; all are done or claimed.
10. **`research/hubbard-response-carried`:** the README looks for `q1.sh` to `q6.sh` under `runs/`; they lie in the folder itself. Its `build.sh` holds a library path of another machine.
