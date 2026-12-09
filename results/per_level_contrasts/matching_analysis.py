#!/usr/bin/env python3
"""Matching analyses (exploratory). For one effects table (contrasts pooling treatment levels within a study, or
one contrast per treatment level) compute, with the frozen matching cells and gates:

  * matched RD (primary estimator) and O/E ratio, family-level t intervals, leave-one-family-out;
  * unmatched RD on the same contrasts and the paired family-level shift (matched - unmatched);
  * the same on two stricter young sets fixed from the age evidence alone: 'synteny_young', at least one synteny
    check found the syntenic window of the outgroup and no homologue in it ('empty_window'); 'strict_young',
    every synteny check did so;
  * gene numbers per contrast: young/ancient in the feature table, eligible after the expression filter,
    and inside matched cells.

Usage: matching_analysis.py --features F --effects E --contract C --design D --set NAME --outdir DIR
  --set selects contrasts of a stratified table: all | no_transgenic | earliest | latest | pooled
"""
import argparse
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd

import sys

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)),
                os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "relative_scale")]
from relative_scale import dersimonian_laird, hier, one_contrast, t_interval  # noqa: E402

EARLY = {"short_term": 0, "prolonged": 1, "3h": 0, "6h": 0, "12h": 1, "24h": 2, "48h": 3, "96h": 4,
         "storage_0d": 0, "storage_30d": 1, "storage_50d": 2, "moderate_10d": 0, "severe_13d": 1}


def unmatched(df, c):
    induced = ((df["log2fc"].to_numpy(float) >= c["induction_log2fc"]) & (df["padj"].to_numpy(float) <= c["fdr"]))
    y = (df["age_class"] == "young").to_numpy()
    a = (df["age_class"] == "ancient").to_numpy()
    return float(induced[y].mean() - induced[a].mean()), float(induced[y].mean()), float(induced[a].mean())


def select(eff, which):
    if which in ("all", "pooled") or "stratum" not in eff:
        return eff
    eff = eff[eff.stratum != "GmACO9_OE"] if which != "all" else eff
    if which in ("earliest", "latest"):
        key = eff[["contrast_id", "experiment_cluster", "stress", "stratum"]].drop_duplicates()
        key["rank"] = key.stratum.map(EARLY)
        keep = []
        for (cl, st), g in key.groupby(["experiment_cluster", "stress"]):
            if g["rank"].isna().all():
                keep += list(g.contrast_id)  # dose or single strata: keep all
            else:
                r = g["rank"].min() if which == "earliest" else g["rank"].max()
                keep += list(g[g["rank"] == r].contrast_id)
        eff = eff[eff.contrast_id.isin(keep)]
    return eff


def summarize(rows, label):
    fam_rd = hier(rows, "rd", "var_rd")
    fam_lr = hier(rows, "log_oe", "var_log_oe")
    fam_un = hier([dict(r, v0=0.0) for r in rows], "rd_unmatched", "v0")
    fams = sorted(fam_rd)
    out = {"label": label, "k": len(fams), "n_contrasts": len(rows)}
    if len(fams) < 2:
        return out, {}
    m, lo, hi, p = t_interval([fam_rd[f][0] for f in fams])
    out["rd"] = dict(estimate=m, ci_low=lo, ci_high=hi, p=p)
    m, lo, hi, p = t_interval([fam_lr[f][0] for f in fams])
    out["oe"] = dict(ratio=math.exp(m), ci_low=math.exp(lo), ci_high=math.exp(hi), p=p)
    m, lo, hi, p = t_interval([fam_un[f][0] for f in fams])
    out["rd_unmatched"] = dict(estimate=m, ci_low=lo, ci_high=hi, p=p)
    d = [fam_rd[f][0] - fam_un[f][0] for f in fams]
    m, lo, hi, p = t_interval(d)
    out["paired_shift"] = dict(estimate=m, ci_low=lo, ci_high=hi, p=p, families_negative=int(sum(x < 0 for x in d)))
    re_ = dersimonian_laird([fam_rd[f][0] for f in fams], [fam_rd[f][1] for f in fams])
    out["rd_random_effects"] = {k: re_[k] for k in ("estimate", "ci_low", "ci_high", "I2")}
    loo = []
    for f in fams:
        mm, l2, h2, _ = t_interval([fam_rd[x][0] for x in fams if x != f])
        loo.append(dict(drop=f, estimate=mm, ci_low=l2, ci_high=h2, inside_margin=bool(l2 > -0.05 and h2 < 0.05)))
    out["leave_one_out"] = loo
    fam = {f: dict(rd=fam_rd[f][0], rd_unmatched=fam_un[f][0], oe=math.exp(fam_lr[f][0])) for f in fams}
    return out, fam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--effects", required=True)
    ap.add_argument("--contract", required=True)
    ap.add_argument("--set", default="pooled")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    c = json.load(open(a.contract))
    f = pd.read_csv(a.features, sep="\t", usecols=["species", "gene_id", "age_class", "age_node", "cds_length", "gc",
                                                    "mappability", "include_primary"], dtype={"gene_id": str})
    f = f[(f.include_primary == 1) & f.age_class.isin(["young", "ancient"])].copy()
    syn = f.age_node.str.extract(r"syn\(([^)]*)\)")[0].fillna("")
    tags = syn.apply(lambda s: [x.split(":")[1] for x in s.split(";") if ":" in x])
    f["strict_young"] = (f.age_class == "young") & tags.apply(lambda t: bool(t) and all(x == "empty_window" for x in t))
    f["synteny_young"] = (f.age_class == "young") & tags.apply(lambda t: any(x == "empty_window" for x in t))
    usecols = ["species", "gene_id", "contrast_id", "experiment_cluster", "taxonomic_family", "stress",
               "control_mean", "log2fc", "padj", "eligible"]
    hdr = pd.read_csv(a.effects, sep="\t", nrows=0).columns
    if "stratum" in hdr:
        usecols.append("stratum")
    eff = pd.read_csv(a.effects, sep="\t", usecols=usecols, dtype={"gene_id": str}, na_values=["NA"])
    eff = select(eff, a.set)
    counts = []
    allf = f.groupby(["species", "age_class"]).size()
    res = {}
    for young_set in ("all_young", "synteny_young", "strict_young"):
        ff = f if young_set == "all_young" else f[(f.age_class == "ancient") | f[young_set]]
        df = eff[eff.eligible == 1].merge(ff.drop(columns=["age_node", "include_primary"]), on=["species", "gene_id"],
                                          how="inner")
        rows = []
        for (sp, cid), g in df.groupby(["species", "contrast_id"], sort=True):
            r = one_contrast(g, c)
            if r is None:
                continue
            ru, py, pa = unmatched(g, c)
            r.update(species=sp, contrast=cid, cluster=g.experiment_cluster.iloc[0], family=g.taxonomic_family.iloc[0],
                     rd_unmatched=ru, p_young_raw=py, p_ancient_raw=pa)
            if young_set == "all_young":
                e_all = eff[(eff.species == sp) & (eff.contrast_id == cid)].merge(
                    f[["species", "gene_id", "age_class"]], on=["species", "gene_id"])
                counts.append(dict(contrast=cid, species=sp, passes_gates=r["ok"],
                                   young_universe=int(allf.get((sp, "young"), 0)),
                                   ancient_universe=int(allf.get((sp, "ancient"), 0)),
                                   young_eligible=int(((e_all.age_class == "young") & (e_all.eligible == 1)).sum()),
                                   ancient_eligible=int(((e_all.age_class == "ancient") & (e_all.eligible == 1)).sum()),
                                   young_matched=int(r["N"]), induced_young=int(r["O"]),
                                   expected_induced_young=round(r["E"], 2)))
            rows.append(r)
        ok = [r for r in rows if r["ok"]]
        s, fam = summarize(ok, f"{a.set}:{young_set}")
        s["contrasts_failing_gates"] = sorted(r["contrast"] for r in rows if not r["ok"])
        s["families"] = fam
        res[young_set] = s
        pd.DataFrame(rows).to_csv(os.path.join(a.outdir, f"contrasts_{a.set}_{young_set}.tsv"), sep="\t", index=False)
    pd.DataFrame(counts).to_csv(os.path.join(a.outdir, f"gene_counts_{a.set}.tsv"), sep="\t", index=False)
    json.dump(res, open(os.path.join(a.outdir, f"summary_{a.set}.json"), "w"), indent=1)
    for k, s in res.items():
        print(k, s.get("k"), {x: s.get(x) for x in ("rd", "rd_unmatched", "paired_shift", "oe")})


if __name__ == "__main__":
    main()
