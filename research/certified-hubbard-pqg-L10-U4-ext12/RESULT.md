# Exact U4 continuation result

Second replay of the exact same frozen selected witness passed, exit0 (first timeout preserved). Raw lower/site:

    -26881090907432633114852689021867/29710560942849126597578981376000

Safe outward rational floor **−452383/500000 = −0.904766/site**, total −452383/5000. Strict gain +0.014728/site compared to previous certified −0.919494/site; 25.26% remaining gap to listed stochastic AFQMC −0.8612/site. Total improvement +0.261052/site vs original cluster/coupling floor −1.165818. Not an exact ground-state estimate/variational record.

Exact check took 224.27 s (model enumeration130.63s), peak RSS1123788KiB. Earlier wall timeout230s occurred with concurrent cloud workloads; no proof JSON from first attempt, exact retry finished before original lane deadline. Mathematical procedure and witness unchanged; no optimization repeated. Numerical proposal and exact result differ ~7.9e−7, and exact checker provides raw enclosure. Full solve and two replay attempts stayed within ~14m. All jobs stopped.

Saved-witness replay (allocate ≥280s on loaded cloud):

    OPENBLAS_NUM_THREADS=1 python exact_finite.py 10 4 50 ext12 ext12_U4_1000.npz U4_replay.json

All source, numerical manifests and unsuccessful repair/checkpoint controls preserved through CANDIDATE_SHA256SUMS.txt. No external submission.
