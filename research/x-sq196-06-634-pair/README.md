# X-sq196-06-634-research-pair (HUB-171)

Question: does the frozen signed quadratic Lanczos state of upstream PR #634 on J1J2/square_196_P_0.6
reproduce its own-sampling -0.47703278(1233) per site (listed -0.476780) in a research-stable 2.6.2
`verify.py pair` with both full samplers?

Frozen inputs (`inputs/`) are copied unchanged from jjoshua2/open-problems
f6b0b5d874c2d1c7f3eb075d57172647de68944b `research/x-j1j2-sq196-frust/transfer/entry/`.
Entry head of #634: 35544e56dcf131e3e9c668c036489b79feea6de9 (read only).

- `diagnostics/probe.json`, `diagnostics/logpsi.json`: fixed-input diagnostics on research-stable 2.6.2 (9d3ac170).
- `diagnostics/throughput_hub171.*`: JAX amplitude throughput of the submitted state (diagnostic).
- `cnative/`: equivalent C host built from the same commit, parity and throughput (diagnostic).

No pair was started: see the research-index log.
