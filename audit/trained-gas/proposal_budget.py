"""Hold the full HEG budget fixed. Compare proposal time with component forecasts."""
from pathlib import Path
from statistics import median
import json
import math

HERE = Path(__file__).resolve().parent

def forecast(sparse, workers=4, adaptive=False):
    report = json.loads((HERE/"proposals.json").read_text())
    assert report["mismatches"] == 0 and report["one_draws_compared"] == 89856
    checks = json.loads((HERE/{4:"workers61.json",8:"workers62.json"}[workers]).read_text())
    assert checks["workers"] == workers
    if adaptive:
        assert sparse
        tuning = json.loads((HERE/"adaptive62.json").read_text())
    out = {}
    for mode, burn in (("one", 677150), ("all", 13350)):
        rows = [r for r in report["rows"] if r["mode"] == mode
                and r["sparse"] == (sparse and mode == "one")]
        def cost(count, *keys):
            group = [sum(r[k] for k in keys) for r in rows if r["count"] == count]
            assert len(group)==3 and all(math.isfinite(t) and t>0 for t in group)
            return median(group)
        warm = cost(50,"draw_s","kernel_s")
        warm_cpu = cost(50,"draw_cpu_s","kernel_cpu_s")
        warm_draw = cost(50,"draw_s")
        if adaptive:
            warm = 50*tuning[mode]["seconds_per_move"]
            warm_cpu = 50*tuning[mode]["cpu_per_move"]
            warm_draw = sum(w["draw_s"] for w in tuning[mode]["history"][1:])/15
        draw = burn/50*warm_draw + 512*cost(184,"draw_s")
        moves = burn/50*warm + 512*cost(184,"draw_s","kernel_s")
        cpu = (burn/50*warm_cpu
               + 512*cost(184,"draw_cpu_s","kernel_cpu_s","energy_cpu_s"))
        energy = 512*cost(184,"energy_s")
        replay = 3600*checks["projected_h_per_sampler"]
        cpu += 256/checks["workers"]*sum(median(checks[m]["cpu_seconds"][1:]) for m in ("revrev","fdpsi"))
        out[mode] = dict(draw_h=draw/3600, moves_including_draw_h=moves/3600,
                         energy_h=energy/3600, replay_h=replay/3600,
                         subtotal_h=(moves+energy+replay)/3600, cpu_h=cpu/3600,
                         burn_ms=1000*warm/50,
                         thin_ms=1000*cost(184,"draw_s","kernel_s")/184)
    elapsed = sum(r["subtotal_h"] for r in out.values())
    cpu = sum(r["cpu_h"] for r in out.values())
    # How fast the 677,150 individual burn moves must run at other measured costs.
    fixed = elapsed - 677150*out["one"]["burn_ms"]/3.6e6
    return dict(**out, sequential_h=elapsed, cpu_h=cpu,
                ideal_concurrency_for_3p5h=cpu/3.5,
                burn_limit_ms=(4-fixed)*3.6e6/677150,
                burn_limit_reserving_30min_ms=(3.5-fixed)*3.6e6/677150)

def sustained():
    """Count cold windows once. Project unmeasured work from later windows."""
    run = json.loads((HERE/"sustained.json").read_text())
    prior = json.loads((HERE/"adaptive62.json").read_text())
    gate = json.loads((HERE/"workers62.json").read_text())
    checks = gate["projected_h_per_sampler"]
    # Measured cold singleton once plus remaining 255 rows at warm throughput.
    close_s = sum(gate[k]["seconds"][0] for k in ("revrev", "fdpsi")) + checks*3600*255/256
    result = {}
    for mode, burn in [("one",677150),("all",13350)]:
        d = run[mode]
        n = d["windows"]
        assert len(d["rows"]) == n+8
        for a,b in zip(d["rows"][:16],prior[mode]["history"],strict=True):
            assert a[:2] == [b["step"],b["acceptance"]]
        warm = [r[2] for r in d["rows"][:n]]
        prod = [r[2] for r in d["rows"][n:]]
        assert all(t>0 and math.isfinite(t) for t in warm+prod)
        step = d["rows"][n-1][0]
        factor = 184 if mode=="one" else 1
        floor = 20*184*factor
        paths = 4*factor*(80*(4*math.pi/3)**(1/3)/step)**2/3
        step_burn = math.ceil(max(floor,min(10*floor,paths))/50)*50
        ms = 1000*sum(warm[16:])/(n-16)/50
        seconds = sum(prod[1:])/7
        production = sum(prod)+(512-8)*seconds
        def project(count):
            assert count >= n*50
            return (sum(warm)+(count-n*50)*ms/1000+production+close_s)/3600
        result[mode] = dict(warm_ms=ms, steady_window_s=seconds, last_step=step,
                            closing_h=close_s/3600, original_burn=burn, step_burn=step_burn,
                            subtotal_h=project(burn), at_last_step_h=project(step_burn))
    return dict(**result, sequential_h=sum(a["subtotal_h"] for a in result.values()),
                at_last_step_h=sum(a["at_last_step_h"] for a in result.values()))


if __name__=="__main__":
    for sparse,workers,tuning in [(False,4,False),(True,4,False),(False,8,False),
                                   (True,8,False),(True,8,True)]:
        print("selected" if sparse else "dense",workers,"uniform" if tuning else "archive",
              json.dumps(forecast(sparse,workers,tuning),indent=2))
    print("sustained",json.dumps(sustained(),indent=2))
