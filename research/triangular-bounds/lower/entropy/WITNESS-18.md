# Files for the 18-site floor at J2 = 0 (-0.5679684 per site)

| File | Bytes | SHA-256 |
|---|---:|---|
| `c18_J2_0.npz` (in this folder): T and the operators X | 479,187 | `8c1084a23464c7a26e98741840869f48d6b688d3a8182962f5f51d283bb87c17` |
| `L18_start_float16.npz`: the original warm start for L, half precision | 129,671,236 | `4d78e8030335595e45cf1a26d90a77e22b3ea03fb2c1f0d3923e252bbe21993d` |
| `L18_final_float64.npz`: the final L, double precision | 518,678,536 | `2e595dd71dccd91f835eddb53229a9a2881c0a609d5c21f382dc23bf8e4598aa` |

Uploaded 2027-01-01, kept for 3 days (temp.sh wants a POST request):

    curl -X POST -o L18_start_float16.npz https://temp.sh/gJrzb/L18_start_float16.npz
    curl -X POST -o L18_final_float64.npz https://temp.sh/UhSRS/L18_final_float64.npz

Both hold one array per spin sector of B (17 sites), named by twice the spin ('1' to '17'): the upper triangle of the symmetric matrix L, row by row (`numpy.triu_indices`), in the path basis
of `Paths` in `floor.py` with the sites in the order of `CLUSTERS[18]`. They are plain numeric arrays; load them with `allow_pickle=False`.

The first proof run kept the final L in half precision only. The double-precision file comes from a second run of the same program with the same start (1 January 2027). It gave the same floor in all
printed digits (-0.5679683393195255), and rounded to half precision it equals the file of the first run bit for bit.

    python corrected.py c18_J2_0.npz start=L18_start_float16.npz single=6 double=3 clip=3e-7 out=final.npz     # finds the final L again, 23 minutes on 4 cores, 7 GB
    python corrected.py c18_J2_0.npz start=L18_final_float64.npz single=0 double=0                             # checks the final L as it is, 9 minutes
