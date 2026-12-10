#!/usr/bin/env python3
"""Review 5: gene populations and fixed induction calls (exploratory; primary contrast set of 38 contrasts).

Populations, per contrast and age class (young / ancient):
  basal     : eligible under the control-sample rule (>= 10 reads in >= 3 control samples) - the primary population;
  activated : eligible under the registered rule only (control expression below the control rule, testable through
              reads in treated samples);
  low-basal : all annotated genes NOT eligible under the control-sample rule (activated genes plus genes that cannot
              be assessed in the contrast); 'activation' = induced (registered-rule calls) per low-basal gene;
  annotated : all annotated young / ancient genes of the feature table; 'detected induction' = induced (registered
              calls) per annotated gene; genes not testable under the registered rule are counted separately as
              'not assessable', not as non-induced, and their share is reported.
Fixed calls: induction status of control-rule genes with the registered BH adjustment (same genes, different
multiple-testing family) to separate composition from re-adjustment.
Unmatched young-minus-ancient differences per population; matched differences (frozen cells) where defined.

Usage (repository root): python results/eligibility_controls/populations.py
"""
import importlib.util
import json
import os

import numpy as np
import pandas as pd

OUT = "results/eligibility_controls/results/extras"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


md = load("md", "results/matching_diagnostics/matching_diagnostics.py")
C = json.load(open("results/protocol/frozen_inputs/contract.json"))
feat = pd.read_csv("results/protocol/frozen_inputs/features.tsv.gz", sep="\t",
                   usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability", "include_primary"],
                   dtype={"gene_id": str})
feat = feat[(feat.include_primary == 1) & feat.age_class.isin(["young", "ancient"])].drop(columns="include_primary")
cols = ["species", "gene_id", "contrast_id", "experiment_cluster", "taxonomic_family", "control_mean", "log2fc",
        "padj", "eligible", "stratum"]
R = pd.read_csv("results/per_level_contrasts/effects/effects_strata.tsv.gz", sep="\t", usecols=cols,
                dtype={"gene_id": str}, na_values=["NA"])
Q = pd.read_csv("results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz", sep="\t",
                usecols=["species", "gene_id", "contrast_id", "padj", "eligible"], dtype={"gene_id": str},
                na_values=["NA"]).rename(columns={"padj": "padj_ctl", "eligible": "el_ctl"})
PRIMARY = set(pd.read_csv("results/eligibility_controls/results/diagnostics/r3_contrasts_no_transgenic.tsv",
                          sep="\t").contrast)
R = R[R.contrast_id.isin(PRIMARY)].rename(columns={"padj": "padj_reg", "eligible": "el_reg"})
D = R.merge(Q, on=["species", "gene_id", "contrast_id"]).merge(feat, on=["species", "gene_id"])
D["ind_reg"] = (D.log2fc >= 1) & (D.padj_reg <= 0.05) & (D.el_reg == 1)
D["ind_ctl"] = (D.log2fc >= 1) & (D.padj_ctl <= 0.05) & (D.el_ctl == 1)
D["is_young"] = D.age_class == "young"


def contrast_rows(fn):
    rows = []
    for cid, g in D.groupby("contrast_id", sort=True):
        m = dict(species=g.species.iloc[0], contrast=cid, cluster=g.experiment_cluster.iloc[0],
                 family=g.taxonomic_family.iloc[0])
        r = fn(g)
        if r is not None:
            rows.append(dict(m, **r))
    return rows


def rates(g, mask, ind):
    y, a = g[mask & g.is_young], g[mask & ~g.is_young]
    if len(y) == 0 or len(a) == 0:
        return None
    return dict(p_young=float(ind[y.index].mean()), p_anc=float(ind[a.index].mean()),
                rd=float(ind[y.index].mean() - ind[a.index].mean()), n_young=len(y), n_anc=len(a))


def summ(rows, key):
    rr = [r for r in rows if r.get(key) is not None and np.isfinite(r[key])]
    fm = md.family_means(rr, key)
    s = md.t_interval(list(fm.values()))
    s["families"] = fm
    return s


res = {}
pops = {
    "basal": lambda g: rates(g, g.el_ctl == 1, g.ind_ctl),
    "basal_with_registered_BH": lambda g: rates(g, g.el_ctl == 1, g.ind_reg),
    "registered_population": lambda g: rates(g, g.el_reg == 1, g.ind_reg),
    "activated": lambda g: rates(g, (g.el_reg == 1) & (g.el_ctl == 0), g.ind_reg),
    "low_basal_activation": lambda g: rates(g, g.el_ctl == 0, g.ind_reg),
    "annotated_detected_induction": lambda g: rates(g, pd.Series(True, index=g.index), g.ind_reg),
}
for name, fn in pops.items():
    rows = contrast_rows(fn)
    res[name] = {k: summ(rows, k) for k in ("p_young", "p_anc", "rd")}
    res[name]["n_young_total"] = int(sum(r["n_young"] for r in rows))
    res[name]["n_anc_total"] = int(sum(r["n_anc"] for r in rows))
# share of annotated genes that are assessable (registered rule) and basally expressed, by age
rows = contrast_rows(lambda g: dict(
    assess_young=float((g[g.is_young].el_reg == 1).mean()), assess_anc=float((g[~g.is_young].el_reg == 1).mean()),
    basal_young=float((g[g.is_young].el_ctl == 1).mean()), basal_anc=float((g[~g.is_young].el_ctl == 1).mean())))
res["shares_of_annotated"] = {k: summ(rows, k) for k in ("assess_young", "assess_anc", "basal_young", "basal_anc")}


# matched differences: basal genes with registered BH (fixed-calls variant) and activated genes (no gates)
def matched(mask_fn, ind_col):
    rows = []
    for cid, g in D.groupby("contrast_id", sort=True):
        m = dict(species=g.species.iloc[0], contrast=cid, cluster=g.experiment_cluster.iloc[0],
                 family=g.taxonomic_family.iloc[0])
        gg = g[mask_fn(g)].copy()
        gg["padj"] = np.where(gg[ind_col], 0.0, 1.0)  # induction status carried through padj for md.analyse
        gg["log2fc"] = np.where(gg[ind_col], np.maximum(gg.log2fc, 1.0), np.minimum(gg.log2fc, 0.0))
        if gg.is_young.sum() < 5:
            continue
        r = md.analyse(gg, C, md.COVS)
        if r is not None:
            rows.append(dict(m, **r))
    return rows


for name, fn, col in (("basal_with_registered_BH_matched", lambda g: g.el_ctl == 1, "ind_reg"),
                      ("basal_matched_check", lambda g: g.el_ctl == 1, "ind_ctl"),
                      ("activated_matched_no_gates", lambda g: (g.el_reg == 1) & (g.el_ctl == 0), "ind_reg")):
    rows = matched(fn, col)
    res[name] = dict(matched=summ(rows, "rd_matched"), unmatched=summ(rows, "rd_unmatched"),
                     coverage_median=float(np.median([r["coverage"] for r in rows])),
                     n_young_matched=int(sum(r["n_matched"] for r in rows)))
json.dump(res, open(os.path.join(OUT, "populations.json"), "w"), indent=1, default=float)
P = lambda s: f"{100 * s['estimate']:+.2f} ({100 * s['ci_low']:+.2f} to {100 * s['ci_high']:+.2f}) k={s['k']}"
for k, v in res.items():
    if "rd" in v:
        print(f"{k:32s} young {P(v['p_young'])} | anc {P(v['p_anc'])} | RD {P(v['rd'])} | n {v['n_young_total']}/{v['n_anc_total']}")
    elif "matched" in v:
        print(f"{k:32s} matched {P(v['matched'])} unmatched {P(v['unmatched'])} cov {v['coverage_median']:.2f} n {v['n_young_matched']}")
    else:
        print(k, {kk: P(vv) for kk, vv in v.items()})
