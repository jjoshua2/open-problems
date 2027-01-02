# Fresh full plain pair, HEG3D/sc_27_P_27_0_2 rs 2 — research only

- index_commit: 402ab7ac7caf6ce2fa761891bcf8934b6063b513 (frozen ./index; do not update during the run)
- verifier: research-stable bcf4ff03aa443d658e4a337144ad6b573a8effc7 (2.11.0)
- claim: claims/X-sc27-rs2-plain-pair-v211.md, pushed as 9069cfda3e78856df6e9deb3c58b55b9f80cc1bb
- Budget: 131,072 samples per sampler, seeds 27213301 (first), 27213303 (second), 30 h maximum per sampler.
- The pinned pair CLI has no sample-count flag. launch_pair.py runs the unchanged index/verify.py pair and adds
  --min-samples 131072 to both score subprocesses. See budget.json and runner.log. Verifier files are unchanged.
- Checkpoints: pair/first.json.progress.npz and pair/second.json.progress.npz. First save after the first burn-in block,
  then at the first block boundary at least 1800 s after the previous save, at the end of burn-in, and after the last block.
  The verifier clears a sampler's checkpoint after its final card is accepted.
- Progress counters: pair/first.progress and pair/second.progress. Logs: pair/*.log and runner.log.
- Status: /workspace/sc27-rs2-pair-v211/status.sh
- Launch/resume (only after confirming no process remains):
  cd /workspace/sc27-rs2-pair-v211 && setsid nohup ./run.sh >> runner.log 2>&1 < /dev/null &
- Do not combine with cards from earlier runs or other verifier revisions.
