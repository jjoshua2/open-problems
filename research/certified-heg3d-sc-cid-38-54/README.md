# Exact SC electron gas CID refinement, N38 and N54

Four final variational energy uppers (Ha/e), official geometries pinned at 8f93cdc52874c5da118c520485f6ce9b5d2eda16:

| Instance | Upper | certified lower (existing) |
|---|---:|---:|
| sc_38_P_19_19_0.5 | 3.2197755253 | 3.047716 |
| sc_38_P_19_19_1 | 0.5395675368 | 0.454734 |
| sc_54_P_27_27_0.5 | 3.2383750918 | 3.059621 |
| sc_54_P_27_27_1 | 0.5488965683 | 0.459382 |

Four exact CID states, each 12001 determinants, and four intermediate states independently replayed with arbitrary-width Python CAR, independent Ewald enclosure, and official metadata readback. All beat HF and their 6001-determinant predecessors; not numerical SOTA compared with listed Monte Carlo. 19/36 strict improved charge caps, max S reduced 14→13 and 18→17 at rs=1, not phase conclusions. Combine four ordered parts to reconstruct gzip archive (SHA256 242c02d6af0295961b48da9b2e7959657f40bfc38f9f64a107d85907b7be5644). Independent audit and source code retained below.
