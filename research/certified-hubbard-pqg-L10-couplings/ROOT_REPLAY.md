All three root exact saved-witness replays independently matched original JSON byte-for-byte (U4 98.73s, U6 56.28s, U8 34.02s). Restore each selected proof using `cat witness/U4_800.npz.part* > U4_800.npz` (and U6/U8 likewise; SHA below). The manifest also inventories non-selected interim and warm restart files retained by research lane, not required for exact replay; these are not included here. They can be regenerated with batch.sh. The original attributed `run.py` dependency is pinned in the adjacent L10 U2 archive (deps/run.py); reconstruct the same sibling location described there. Use the U2 witness from that archived package to regenerate cold/warm numerical proposals. For independent checking of selected witnesses, no optimizer state is needed.

```
U4 exact matched
U6 exact matched
U8 exact matched
d8e1fd05e7723d0cb8c7d9ffa0f21fe07feda27127cd7e994349f7547696362a  U4_800.npz
82850759830ad9586760fa3cc4691406165fc077eaecad5c5f989d6686a86c1d  U6_800.npz
049ac622cf01e4348acf80bbe0b67521113a4e6f04ed0f8bb03a67f1444a187a  U8_800.npz

```
