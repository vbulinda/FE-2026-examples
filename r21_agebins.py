"""Collect age-bin clinical incidence and population from MalariaSummaryReport_monthly.json for experiments.
Run in ~/FE-2026-examples:  python r21_agebins.py <outfile.csv> <tag>:<experiment_id> [<tag>:<experiment_id> ...]
Writes one row per scenario, simulation, report time and age bin."""
import sys, glob, json, os
import pandas as pd
out = sys.argv[1]; rows = []
for arg in sys.argv[2:]:
    tag, eid = arg.split(":")
    sims = glob.glob(f"experiments/e_*_{eid}/*/output/MalariaSummaryReport_monthly.json")
    print(tag, eid, len(sims), "simulations")
    for f in sims:
        sd = os.path.dirname(os.path.dirname(f))
        cfg = json.load(open(os.path.join(sd, "config.json")))
        cfg = cfg.get("parameters", cfg)
        x, seed = round(float(cfg["x_Temporary_Larval_Habitat"]), 4), int(cfg["Run_Number"])
        d = json.load(open(f))
        t = d["DataByTime"]["Time Of Report"]; a = d["DataByTimeAndAgeBins"]
        for i, tt in enumerate(t):
            for b in range(3):
                rows.append(dict(scenario=tag, xTLH=x, Run_Number=seed, time=tt, bin=b,
                                 inc=a["Annual Clinical Incidence by Age Bin"][i][b],
                                 pop=a["Average Population by Age Bin"][i][b],
                                 pfpr=a["PfPR by Age Bin"][i][b]))
pd.DataFrame(rows).to_csv(out, index=False)
print("wrote", out, len(rows), "rows")
