# SPDX-License-Identifier: Apache-2.0
"""Reuse the saved chain deletions in direct energies and signed Flex gains.

Run from research/heg-periodic-fields. Pure stdlib, no new random sampling.
"""
import argparse
import json
from math import fsum, hypot, sqrt
from statistics import fmean

import flex_result as fr


def verify_json(archive, computed, path="root"):
    """Permit only rounding in float reductions. Keep metadata and types exact."""
    assert type(archive) is type(computed), path
    if isinstance(archive, dict):
        assert archive.keys() == computed.keys(), path
        for key, val in archive.items():
            verify_json(val, computed[key], f"{path}.{key}")
    elif isinstance(archive, list):
        assert len(archive) == len(computed), path
        for i, (left, right) in enumerate(zip(archive, computed)):
            verify_json(left, right, f"{path}[{i}]")
    elif isinstance(archive, float):
        assert abs(archive-computed) < 5.e-10, (path, archive, computed)
    else:
        assert archive == computed, (path, archive, computed)


def cov(a, b):
    """One independent stratum, same leave-one-chain-out order in both lists."""
    n = len(a)
    assert n == len(b) and n >= 2
    u, v = fmean(a), fmean(b)
    return ((n-1)/n)*fsum((x-u)*(y-v) for x, y in zip(a, b))


def ratios(job, field):
    """Full bank ratio and deletions. Gas 'bounded' aliases ordinary E."""
    name, = job["forms"][field]
    assert job["forms"][field][name] == 1
    idx = job["names"].index(name)
    w = [s[idx] for s in job["sums"]]
    assert len(w) == len(job["motion"]["chainIDs"]) == 12
    a, b = map(fsum, zip(*w))
    assert b > 0 and all(b-y > 0 for _, y in w)
    leave = [(a-x)/(b-y) for x, y in w]
    fr.match([a/b, sqrt(cov(leave, leave))], job["stats"][field]["value"])
    return a/b, leave


def contrast(c, m):
    return fsum(a*b*m[i][j] for i, a in enumerate(c) for j, b in enumerate(c))


def joint(direct, paired, field):
    x, a = (direct[k] for k in paired["cfg"]["keys"])
    assert x["count"] == 4*a["count"] == 8192
    mx, dx = ratios(x, field)
    ma, da = ratios(a, field)
    z = paired["stats"]["gain"]
    g, se = z["value"]
    bx, ba = ([row[0] for row in v] for v in paired["diagnostics"]["gainDeleted"])
    vv = cov(bx, bx) + cov(ba, ba)
    fr.match([sqrt(vv)], [se])
    # X and A are independently sampled. The bridge uses a subset of both.
    mat = [[cov(dx,dx), 0., cov(dx,bx)], [0., cov(da,da), cov(da,ba)],
           [cov(dx,bx), cov(da,ba), vv]]
    direct_blocks = [max(j["stats"][field]["blocks"].values()) for j in (x, a)]
    mb = max(z["blocks"].values())

    def row(cx, ca, cg):
        cs = (cx, ca, cg)
        value = cx*mx + ca*ma + cg*g
        s = sqrt(contrast(cs, mat))
        # Independent calculation by applying the contrast before jackknifing.
        u = [cx*e+cg*h for e, h in zip(dx, bx)]
        v = [ca*e+cg*h for e, h in zip(da, ba)]
        fr.match([s], [sqrt(cov(u, u)+cov(v, v))])
        bound = hypot(cx*direct_blocks[0], ca*direct_blocks[1]) + abs(cg)*mb
        return [value, s, bound]

    # The first element of "gain" is positive if Flex lowers the energy.
    return dict(covXAG=mat, Cross=row(1, 0, 0), Flex=row(0, 1, 0), gain=row(0, 0, 1),
                corrected=row(1, 0, -1), residual=row(1, -1, -1), combined=row(.8, .2, -.8))


def weighted(terms):
    """Components are from independent strata. Combine envelope bounds in RSS."""
    return [fsum(a*z[0] for a, z in terms),
            *(hypot(*(a*z[i] for a, z in terms)) for i in (1, 2))]


def reduce_jobs(entries, pairs):
    result = {}
    for field in ("Cross", "Flex", "gain", "corrected", "residual", "combined"):
        row = {p: weighted([(1/len(pairs), entries[p,i,t][field]) for i,t in pairs])
               for p in "GC"}
        row["gap"] = weighted([(1., row["G"]), (-1., row["C"])])
        result[field] = row
    return result


def check():
    # Toy bridge g=X-A. Same-chain residual must vanish for any unequal chain
    # fluctuations. Reversing one chain order keeps all marginal errors intact.
    x, a = [1., -1., .5, -.5], [1., 2., 4., 8.]
    neg = [-v for v in a]
    vx, va = cov(x, x), cov(a, a)
    matrix = [[vx, 0., vx], [0., va, cov(a, neg)], [vx, cov(a, neg), vx+va]]
    fr.match([contrast((1,-1,-1), matrix), contrast((.8,.2,-.8), matrix)], [0., va])
    matrix[1][2] = matrix[2][1] = cov(a, neg[::-1])
    assert contrast((1,-1,-1), matrix) > 0


def build(with_mala=True):
    check()
    direct, _, bridge, info = fr.audit(include_mala=with_mala)
    original = fr.read("flex_result")
    verify_json(original, fr.digest_results())
    groups = dict(HMC=fr.PAIRS)
    if with_mala:
        groups.update(MALA=[(2,0),(2,1)], all=fr.PAIRS+[(2,0),(2,1)])
        info["warnings"]["A2"] = {k: fr.read("gap128r31A2")[k] for k in ("weights", "flags")}
    out = dict(note="Post-hoc sensitivity, microHa/e. Each triplet gives estimate, chain SE and "
                    "triangle envelope on reported block SEs. G-C is gap. Gain is Cross-Flex. "
                    "Corrected=Cross-gain. Residual=corrected-Flex. Combined=.8 corrected+.2 Flex. "
                    "All rows share data. Only distinct chain strata enter independently.",
               audit=info, jobs={}, pooled={})
    for f in ("E", "bounded"):
        jobs = {k:joint(direct,z,f) for k,z in bridge.items()}
        out["jobs"][f] = {bridge[k]["label"]:v for k,v in jobs.items()}
        for group, pairs in groups.items():
            groupout = out["pooled"].setdefault(group, {})
            for label, subset in [("both",pairs),("10",[k for k in pairs if k[1]==0]),
                                   ("11",[k for k in pairs if k[1]==1])]:
                row = reduce_jobs(jobs, subset)
                groupout.setdefault(f, {})[label] = row
                if label != "both":
                    continue
                if group == "HMC":
                    old = original["directAndBridge"]["all"]
                    for p in ("G", "C", "gap"):
                        fr.match(row["Flex"][p][:2], old[f][p][:2])
                        fr.match(row["gain"][p][:2], old["gain"][p][:2])
                elif group == "MALA":
                    for p in ("G", "C"):
                        fr.match(row["Flex"][p][:2], fr.read("gap128r31A2")["all"][f][p]["value"])
                        s = fr.read(f"threePool{p}r2t01p1024")["pooled"]["stats"]
                        fr.match(row["gain"][p][:2], s["gain"]["value"])
                        # The largest block can occur at a different length in each twist.
                        assert row["gain"][p][2] + 1.e-10 >= s["gain"]["maxBlockSE"]
    return out


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hmc-only", action="store_true", help="test initial HMC only, no file")
    parser.add_argument("--check", action="store_true", help="verify archived reduction")
    args = parser.parse_args()
    assert not (args.hmc_only and args.check)
    result = build(not args.hmc_only)
    for g, v in result["pooled"].items():
        for f, b in v.items():
            print(g, f, {k: [round(z,4) for z in row["gap"]] for k,row in b["both"].items()})
    if args.check:
        verify_json(fr.read("samechains"), result)
    elif not args.hmc_only:
        with (fr.OUT/"samechains.json").open("x") as fp:
            json.dump(result, fp, indent=1, allow_nan=False)
            fp.write("\n")


if __name__ == "__main__":
    main()
