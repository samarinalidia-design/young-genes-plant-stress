#!/usr/bin/env python3
"""Within-family relation between control expression and induction (review: is the Fig. 4 decline a composition
effect of families entering different bins?). Per family: induction rate per expression bin (contrasts with >= 10
genes in the bin, averaged as in Fig. 4) and Spearman correlation between bin and rate, for ancient and young genes;
plus the family-mean decline using only bins present in every family (fixed family composition).
Usage (repository root): python results/eligibility_controls/within_family_trend.py"""
import json
import numpy as np
import pandas as pd
from scipy import stats
d = pd.read_csv("results/eligibility_controls/results/extras/fig4_bins_per_contrast_own.tsv", sep="\t")
d = d[d.n >= 10]
fam = d.groupby(["family", "species", "cluster", "bin", "age"]).rate.mean().groupby(["family", "bin", "age"]).mean().reset_index()
out = {"per_family": {}}
for (f, age), h in fam.groupby(["family", "age"]):
    h = h.sort_values("bin")
    rho = stats.spearmanr(h.bin, h.rate)[0] if len(h) >= 3 else float("nan")
    out["per_family"].setdefault(f, {})[age] = dict(bins=h.bin.tolist(), rates=h.rate.round(4).tolist(), rho=float(rho))
for age in ("ancient", "young"):
    r = [v[age]["rho"] for v in out["per_family"].values() if age in v and np.isfinite(v[age]["rho"])]
    out[f"{age}_families_negative_rho"] = f"{sum(x < 0 for x in r)}/{len(r)}"
    out[f"{age}_median_rho"] = float(np.median(r))
    h = fam[fam.age == age]
    common = sorted(set.intersection(*[set(g.bin) for _, g in h.groupby("family")]))
    hc = h[h.bin.isin(common)]
    out[f"{age}_common_bins"] = common
    out[f"{age}_common_bin_means"] = hc.groupby("bin").rate.mean().round(4).to_dict()
    out[f"{age}_common_bin_families"] = int(hc.family.nunique())
fam.to_csv("results/eligibility_controls/results/extras/fig4_per_family.tsv", sep="\t", index=False)
json.dump(out, open("results/eligibility_controls/results/extras/within_family_trend.json", "w"), indent=1, default=float)
print({k: v for k, v in out.items() if k != "per_family"})
for f, v in out["per_family"].items(): print(f, {a: round(x["rho"], 2) for a, x in v.items()})
