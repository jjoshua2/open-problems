Root independently replayed the exact witness; raw Fraction matched byte-for-byte (42.12s, RSS 306732 KiB, exit 0). To restore the witness, `cat witness/L10_U2_minimal.npz.part* > L10_U2_minimal.npz` and verify `sha256sum -c EXACT_SHA256SUMS.txt`. The pinned original operator enumeration is in `deps/run.py`; copy to the adjacent directory `../lts_hubbard_comp346726/run.py` expected by unchanged exact_finite.py before replay. The 4x4 legacy control uses its previously archived witness, not this case.

```
{
  "lower": "-120449655034993790290083547216707/99035203142830421991929937920000",
  "decimal": "-1216231/1000000",
  "main": "-21339546455057/17592186044416",
  "resX": "2927937968208895451096707/99035203142830421991929937920000",
  "resZ": "45499360427006261507/2475880078570760549798248448",
  "psd_loss": "60784045795209391975/18889465931478580854784",
  "Q": 17592186044416,
  "root_intervals": [
    [
      2517588727560787,
      2517588727560788
    ],
    [
      2647149443198254,
      2647149443198256
    ],
    [
      4283177772395135,
      4283177772395136
    ]
  ],
  "root_den": 1125899906842624
}81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12  lts_hubbard_comp346726/run.py
5d2e2620ea3e9968dab02ec60f83d558112bf354a160e6fcb86d78db4e5d417a  lts_hubbard_ext36_L10/L10_U2_minimal.npz

```
