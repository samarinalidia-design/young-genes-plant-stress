#!/usr/bin/env python3
"""Additional analyses for the primary (control-sample eligibility) design. Exploratory.

1. Eligibility x reference 2x2 on a common contrast set: young-minus-ancient difference with the registered rule or
   the control-only rule, against all or matched ancient genes (gates of the primary design define the set).
2. Genes admitted only through reads in treated samples (eligible under the registered rule, not under the control
   rule): number, share of young and ancient eligible genes, induction rate.
3. Leave-one-family-out of matched difference and shift; salt (incl. saline-alkali) only; sign test.
4. Induction probability by bin of control expression (Fig. 4): own control expression (primary set) and control
   expression from the other control groups of the same study.

Usage (repository root): python results/eligibility_controls/primary_extras.py
"""
import collections
import importlib.util
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

OUT = "results/eligibility_controls/results/extras"
os.makedirs(OUT, exist_ok=True)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


md = load("md", "results/matching_diagnostics/matching_diagnostics.py")
C = json.load(open("results/protocol/frozen_inputs/contract.json"))
COVS = md.COVS
feat = pd.read_csv("results/protocol/frozen_inputs/features.tsv.gz", sep="\t",
                   usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability", "include_primary"],
                   dtype={"gene_id": str})
feat = feat[(feat.include_primary == 1) & feat.age_class.isin(["young", "ancient"])].drop(columns="include_primary")
cols = ["species", "gene_id", "contrast_id", "experiment_cluster", "taxonomic_family", "stress", "control_mean",
        "log2fc", "padj", "eligible", "stratum"]
reg = pd.read_csv("results/per_level_contrasts/effects/effects_strata.tsv.gz", sep="\t", usecols=cols,
                  dtype={"gene_id": str}, na_values=["NA"])
ctl = pd.read_csv("results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz", sep="\t", usecols=cols,
                  dtype={"gene_id": str}, na_values=["NA"])
reg, ctl = (x[x.stratum != "GmACO9_OE"] for x in (reg, ctl))
PRIMARY = set(pd.read_csv("results/eligibility_controls/results/diagnostics/r3_contrasts_no_transgenic.tsv",
                          sep="\t").contrast)
REGSET = set(pd.read_csv("results/matching_diagnostics/results/r3_contrasts_no_transgenic.tsv", sep="\t").contrast)
print("primary contrasts", len(PRIMARY), "registered-rule contrasts", len(REGSET), "common", len(PRIMARY & REGSET))


def meta(g):
    return dict(species=g.species.iloc[0], contrast=g.contrast_id.iloc[0], cluster=g.experiment_cluster.iloc[0],
                family=g.taxonomic_family.iloc[0], stress=g.stress.iloc[0])


def rows_for(eff, cset):
    out = []
    for cid, g in eff[eff.contrast_id.isin(cset) & (eff.eligible == 1)].groupby("contrast_id", sort=True):
        m = meta(g)
        g = g.merge(feat, on=["species", "gene_id"])
        g["is_young"] = g.age_class == "young"
        r = md.analyse(g, C, COVS)
        out.append(dict(m, **r))
    return out


def est(rows, key, drop=()):
    s = md.summarize(rows, key, drop)
    return s


def pct(s):
    return dict(est=round(100 * s["estimate"], 2), lo=round(100 * s["ci_low"], 2), hi=round(100 * s["ci_high"], 2),
                p=round(s["p"], 4), k=s["k"])


def paired(a, b):  # b - a over families
    fams = sorted(a["families"])
    d = [b["families"][f] - a["families"][f] for f in fams]
    s = md.t_interval(d)
    s["families_negative"] = int(sum(x < 0 for x in d))
    s["families"] = dict(zip(fams, d))
    return s


res = {}
# ------------------------------------------------------------------ 1. 2x2 on the primary contrast set
for setname, cset in (("primary_set", PRIMARY), ("registered_set", REGSET)):
    R, Q = rows_for(reg, cset), rows_for(ctl, cset)
    cell = {"registered_unmatched": est(R, "rd_unmatched"), "registered_matched": est(R, "rd_matched"),
            "controls_unmatched": est(Q, "rd_unmatched"), "controls_matched": est(Q, "rd_matched")}
    eff_ = {"eligibility_effect_unmatched": paired(cell["registered_unmatched"], cell["controls_unmatched"]),
            "eligibility_effect_matched": paired(cell["registered_matched"], cell["controls_matched"]),
            "matching_shift_registered": paired(cell["registered_unmatched"], cell["registered_matched"]),
            "matching_shift_controls": paired(cell["controls_unmatched"], cell["controls_matched"]),
            "total_registered_unmatched_to_controls_matched": paired(cell["registered_unmatched"],
                                                                      cell["controls_matched"])}
    rates = {f"{rule}_{k}": est(rows, k) for rule, rows in (("registered", R), ("controls", Q))
             for k in ("p_young_all", "p_anc_all", "p_young_matched", "p_anc_matched")}
    res[f"two_by_two_{setname}"] = dict(n_contrasts=len(cset), cells=cell, effects=eff_, rates=rates)
    print(f"\n2x2 on {setname} ({len(cset)} contrasts)")
    for k, v in {**cell, **eff_, **rates}.items():
        print(f"  {k:48s}", pct(v), ("neg %d" % v["families_negative"]) if "families_negative" in v else "")

# ------------------------------------------------------------------ 2. genes admitted only through treated reads
m = reg[reg.contrast_id.isin(PRIMARY)][["species", "gene_id", "contrast_id", "taxonomic_family", "control_mean",
                                        "log2fc", "padj", "eligible"]].merge(
    ctl[["species", "gene_id", "contrast_id", "eligible"]].rename(columns={"eligible": "el_ctl"}),
    on=["species", "gene_id", "contrast_id"]).merge(feat[["species", "gene_id", "age_class"]], on=["species", "gene_id"])
m = m[m.eligible == 1]
m["only_treated"] = m.el_ctl == 0
m["induced"] = (m.log2fc >= 1) & (m.padj <= 0.05)
m["up"] = m.log2fc > 0
tab = []
for age, h in m.groupby("age_class"):
    o = h[h.only_treated]
    tab.append(dict(age=age, eligible_registered=len(h), admitted_only_by_treated=len(o),
                    share=len(o) / len(h), induced_among_them=float(o.induced.mean()),
                    upregulated_among_them=float(o.up.mean()),
                    median_control_mean_them=float(o.control_mean.median()),
                    induced_among_rest=float(h[~h.only_treated].induced.mean()),
                    share_of_all_induced_genes=float(o.induced.sum() / h.induced.sum())))
# family-level shares (mean of family means of contrast shares)
fam = []
for (f, cid, age), h in m.groupby(["taxonomic_family", "contrast_id", "age_class"]):
    fam.append(dict(family=f, contrast=cid, age=age, share=h.only_treated.mean(),
                    share_induced=(h.only_treated & h.induced).sum() / max(1, h.induced.sum())))
fam = pd.DataFrame(fam).groupby(["family", "age"])[["share", "share_induced"]].mean().unstack()
res["admitted_only_by_treated"] = dict(pooled=tab, family_means={f"{a}|{b}": v for (a, b), v in fam.round(4).to_dict().items()})
print("\nadmitted only via treated reads (pooled over primary contrasts)")
print(pd.DataFrame(tab).round(4).to_string())
print(fam.round(3).to_string())
print("family mean of share:", fam["share"].mean().round(4).to_dict(), "share of induced:",
      fam["share_induced"].mean().round(4).to_dict())

# ------------------------------------------------------------------ 3. LOFO, salt, sign
Q = rows_for(ctl, PRIMARY)
mm, uu = est(Q, "rd_matched"), est(Q, "rd_unmatched")
sh = paired(uu, mm)
lofo = {}
for f in sorted(mm["families"]):
    a, b = est(Q, "rd_unmatched", (f,)), est(Q, "rd_matched", (f,))
    lofo[f] = dict(matched=pct(b), shift=pct(paired(a, b)), negative=paired(a, b)["families_negative"])
res["lofo"] = lofo
print("\nLOFO"); [print(" ", f, v) for f, v in lofo.items()]
res["sign_test"] = dict(neg=sh["families_negative"], k=sh["k"],
                        p=float(stats.binomtest(sh["families_negative"], sh["k"]).pvalue))
print("sign", res["sign_test"])
S = [r for r in Q if r["stress"] == "salt"]
a, b = est(S, "rd_unmatched"), est(S, "rd_matched")
res["salt"] = dict(n=len(S), families=collections.Counter(r["family"] for r in S), unmatched=pct(a), matched=pct(b),
                   shift=pct(paired(a, b)), neg=paired(a, b)["families_negative"])
print("salt", res["salt"])
pd.DataFrame(Q).to_csv(os.path.join(OUT, "primary_contrasts.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ 4. Fig. 4 data
CUTS = np.asarray(C["matching_cuts"]["control"], float)
LAB = [f"{10 ** lo - 1:.0f}-{10 ** hi - 1:.0f}" if hi < 12 else f">{10 ** lo - 1:.0f}" for lo, hi in zip(CUTS[:-1], CUTS[1:])]


def bins(df, xcol, m_):
    x = np.log10(1.0 + df[xcol].to_numpy(float))
    df = df.assign(bin=np.clip(np.searchsorted(CUTS, x, side="right") - 1, 0, len(CUTS) - 2),
                   ind=(df.log2fc >= 1) & (df.padj <= 0.05))
    return [dict(m_, bin=int(b), age="young" if y else "ancient", n=len(h), rate=float(h.ind.mean()))
            for (b, y), h in df.groupby(["bin", "is_young"])]


def bsum(rows, min_n=10, min_fam=3):
    d = pd.DataFrame(rows)
    out = []
    for (b, age), h in d.groupby(["bin", "age"]):
        hr = h[h.n >= min_n].to_dict("records")
        r = dict(bin=b, label=LAB[b], age=age, n_genes=int(h.n.sum()), families=0)
        if hr:
            fm = md.family_means(hr, "rate")
            r["families"] = len(fm)
            r["n_genes_used"] = int(sum(x["n"] for x in hr))
            if len(fm) >= min_fam:
                s = md.t_interval(list(fm.values()))
                r.update(rate=s["estimate"], ci_low=s["ci_low"], ci_high=s["ci_high"])
        out.append(r)
    return pd.DataFrame(out)


design = pd.read_csv("results/per_level_contrasts/design/design_corrected.tsv", sep="\t", dtype=str)
ckey = {(cl, st): (cl, g.control_stratum.iloc[0])
        for (cl, st), g in design[design.arm == "treated"].groupby(["experiment_cluster", "stratum"])}
allc = pd.read_csv("results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz", sep="\t",
                   usecols=["species", "gene_id", "contrast_id", "experiment_cluster", "stratum", "control_mean"],
                   dtype={"gene_id": str})
allc["ckey"] = [ckey.get((cl, st)) for cl, st in zip(allc.experiment_cluster, allc.stratum)]
own, ind = [], []
for cid, g in ctl[ctl.contrast_id.isin(PRIMARY) & (ctl.eligible == 1)].groupby("contrast_id"):
    m_ = meta(g)
    gg = g.merge(feat, on=["species", "gene_id"])
    gg["is_young"] = gg.age_class == "young"
    own += bins(gg, "control_mean", m_)
    gs = allc[allc.species == m_["species"]]
    keys = sorted({k for k in gs.ckey if k is not None})
    if len(keys) > 1:
        k_ = gs[gs.contrast_id == cid].ckey.iloc[0]
        cm = gs.groupby(["ckey", "gene_id"]).control_mean.first().unstack(0)
        gg["control_other"] = gg.gene_id.map(cm[[x for x in keys if x != k_]].mean(axis=1)).to_numpy(float)
        ind += bins(gg[np.isfinite(gg.control_other)], "control_other", m_)
fo, fi = bsum(own), bsum(ind)
pd.DataFrame(own).to_csv(os.path.join(OUT, "fig4_bins_per_contrast_own.tsv"), sep="\t", index=False)
pd.DataFrame(ind).to_csv(os.path.join(OUT, "fig4_bins_per_contrast_independent.tsv"), sep="\t", index=False)
fo.to_csv(os.path.join(OUT, "fig4_own_controls.tsv"), sep="\t", index=False)
fi.to_csv(os.path.join(OUT, "fig4_independent_controls.tsv"), sep="\t", index=False)
print(fo.round(3).to_string()); print(fi.round(3).to_string())
json.dump(res, open(os.path.join(OUT, "primary_extras.json"), "w"), indent=1, default=float)
