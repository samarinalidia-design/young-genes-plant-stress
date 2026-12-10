#!/usr/bin/env python3
"""Analyses requested in the fourth (pre-submission) review; exploratory, one contrast per treatment level.

1. Gene-eligibility rule (review 4.3). The registered rule counts reads in any three samples, treated or control,
   so a gene silent in controls can become eligible because it is induced. Alternative rules are applied post hoc
   to the per-level DESeq2 results: DESeq2 was run with independentFiltering=FALSE, so log2 fold changes and Wald
   statistics do not depend on the eligible set; Wald P values are recovered as 2*Phi(-|log2FC/SE|) and BH
   adjustment is recomputed among the genes eligible under each rule (checked against the stored padj).
2. Leave-one-family-out for the matched difference and the shift; exact sign test for 9/9 negative shifts.
3. Salt (including saline-alkali) contrasts only.
4. Difference between the shifts obtained with the contrast's own and with independent control expression
   (paired over the five families), with its interval.
5. Matching on length-normalized control expression (normalized counts per kb of CDS) instead of counts.
6. Induction probability by bin of control expression for young and ancient genes (new Fig. 4): bins by the
   contrast's own control expression (44 contrasts, nine families) and by control expression measured in the other
   control groups of the same study (five families).

Usage: python results/review4/review4_analyses.py   (from the repository root)
"""
import collections
import gzip
import importlib.util
import json
import math
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.getcwd()
OUT = os.path.join(ROOT, "results", "review4", "results")
os.makedirs(OUT, exist_ok=True)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


md = load("md", "results/matching_diagnostics/matching_diagnostics.py")
rs = load("rs", "results/per_level_contrasts/rederive_strata.py")
C = json.load(open("results/protocol/frozen_inputs/contract.json"))
COVS = md.COVS

# ------------------------------------------------------------------ data
feat = pd.read_csv("results/protocol/frozen_inputs/features.tsv.gz", sep="\t",
                   usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability", "include_primary"],
                   dtype={"gene_id": str})
universe = {sp: set(g.gene_id) for sp, g in feat.groupby("species")}
feat = feat[(feat.include_primary == 1) & feat.age_class.isin(["young", "ancient"])].drop(columns="include_primary")
eff = pd.read_csv("results/per_level_contrasts/effects/effects_strata.tsv.gz", sep="\t", dtype={"gene_id": str},
                  na_values=["NA"])
eff_all = eff  # includes the transgenic line, used only for control-group means
eff = eff[eff.stratum != "GmACO9_OE"]
design = pd.read_csv("results/per_level_contrasts/design/design_corrected.tsv", sep="\t", dtype=str)
jobs = {j["cid"]: j for j in rs.plan(design, "strata")}
idx = rs.run_index("results/derived/validation")

# main contrast set (gates passed with all four covariates), from the revision-3 output
r3 = pd.read_csv("results/matching_diagnostics/results/r3_contrasts_no_transgenic.tsv", sep="\t")
MAIN = set(r3.contrast)
assert len(MAIN) == 44, len(MAIN)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def raw_counts(cid, species):
    """Raw integer counts (genes x runs) mapped to the species universe exactly as in rederive_strata.one()."""
    j = jobs[cid]
    ids = j["ctrl"] + j["treat"]
    cts = {i: rs.read_counts(idx[i]) for i in ids}
    names = set().union(*[set(cts[i]) for i in ids])
    _, _, mp = rs.best_crosswalk(sorted(names), universe[species])
    agg = {}
    for i in ids:
        d = collections.defaultdict(float)
        for g, v in cts[i].items():
            u = mp.get(g)
            if u is not None:
                d[u] += v
        agg[i] = d
    genes = sorted(universe[species])
    m = pd.DataFrame({i: [int(round(agg[i].get(g, 0.0))) for g in genes] for i in ids}, index=genes)
    return m[j["ctrl"]], m[j["treat"]]


RULES = {
    "registered: >=3 of all samples >=10": lambda c, t: ((pd.concat([c, t], axis=1) >= 10).sum(1) >= 3),
    "controls only: >=3 control samples >=10": lambda c, t: ((c >= 10).sum(1) >= 3),
    "controls only: all control samples >=10": lambda c, t: ((c >= 10).all(1)),
    "controls only: >=3 control samples >=5": lambda c, t: ((c >= 5).sum(1) >= 3),
    "controls only: >=3 control samples >=20": lambda c, t: ((c >= 20).sum(1) >= 3),
    "controls only: >=3 control samples >=50": lambda c, t: ((c >= 50).sum(1) >= 3),
    "both arms: all samples >=10": lambda c, t: ((pd.concat([c, t], axis=1) >= 10).all(1)),
}


def contrast_meta(g):
    return dict(species=g.species.iloc[0], contrast=g.contrast_id.iloc[0], cluster=g.experiment_cluster.iloc[0],
                family=g.taxonomic_family.iloc[0], stress=g.stress.iloc[0])


def shift_summary(rows, key_m="rd_matched", key_u="rd_unmatched", drop=()):
    s_m, s_u = md.summarize(rows, key_m, drop), md.summarize(rows, key_u, drop)
    fams = sorted(s_m["families"])
    d = [s_m["families"][f] - s_u["families"][f] for f in fams]
    sh = md.t_interval(d)
    sh["families_negative"] = int(sum(x < 0 for x in d))
    sh["families"] = dict(zip(fams, d))
    return dict(unmatched=s_u, matched=s_m, shift=sh, n_contrasts=len(rows))


def pp(s):  # compact, percentage points
    f = lambda x: round(100 * x, 2)
    return {k: dict(est=f(v["estimate"]), lo=f(v["ci_low"]), hi=f(v["ci_high"]), k=v["k"],
                    **({"neg": v["families_negative"]} if "families_negative" in v else {}))
            for k, v in s.items() if isinstance(v, dict) and "estimate" in v} | {"n_contrasts": s.get("n_contrasts")}


res = {}

# ------------------------------------------------------------------ 1. eligibility rules
filt_rows = collections.defaultdict(list)
check = []
ELIG_KEEP = ("registered: >=3 of all samples >=10", "controls only: >=3 control samples >=10")
ELIG = collections.defaultdict(list)
for cid, g in eff[eff.contrast_id.isin(MAIN)].groupby("contrast_id", sort=True):
    sp = g.species.iloc[0]
    meta = contrast_meta(g)
    c, t = raw_counts(cid, sp)
    g = g.set_index("gene_id")
    finite = np.isfinite(g.log2fc) & np.isfinite(g.lfc_se) & (g.lfc_se > 0)
    pval = pd.Series(2 * stats.norm.sf(np.abs(g.log2fc / g.lfc_se)), index=g.index)
    finite &= np.isfinite(pval)
    # DESeq2 sets the P value (not log2FC/SE) to NA for Cook's-distance outliers; such genes are not eligible under
    # the registered rule although it holds, so they are removed under every rule.
    reg = RULES["registered: >=3 of all samples >=10"](c, t).reindex(g.index).fillna(False).astype(bool)
    cook_na = reg & finite & (g.eligible != 1)
    finite &= ~cook_na
    for name, rule in RULES.items():
        el = rule(c, t).reindex(g.index).fillna(False).astype(bool) & finite
        sub = g[el].copy()
        sub["padj"] = bh(pval[el].to_numpy())
        if name in ELIG_KEEP:
            ELIG[name].append(sub[["padj"]].assign(contrast_id=cid).reset_index())
        if name.startswith("registered"):
            stored = g.loc[g.eligible == 1]
            check.append(dict(contrast=cid, eligible_stored=int(len(stored)), eligible_recomputed=int(el.sum()),
                              same_set=bool(set(stored.index) == set(sub.index)),
                              max_abs_padj_diff=float(np.nanmax(np.abs(sub.padj.reindex(stored.index)
                                                                       - stored.padj))),
                              induction_calls_differ=int(((sub.padj.reindex(stored.index) <= 0.05)
                                                          != (stored.padj <= 0.05)).sum())))
        sub = sub.reset_index().merge(feat, on=["species", "gene_id"])
        sub["is_young"] = sub.age_class == "young"
        r = md.analyse(sub, C, COVS)
        if r is not None:
            filt_rows[name].append(dict(meta, **r, n_young_eligible=int(sub.is_young.sum()),
                                        n_ancient_eligible=int((~sub.is_young).sum())))
pd.DataFrame(check).to_csv(os.path.join(OUT, "eligibility_reproduction_check.tsv"), sep="\t", index=False)
res["eligibility_reproduction"] = dict(
    contrasts=len(check), all_sets_identical=all(x["same_set"] for x in check),
    max_abs_padj_diff=max(x["max_abs_padj_diff"] for x in check),
    induction_calls_differ=sum(x["induction_calls_differ"] for x in check))
res["eligibility_rules"] = {}
for name, rows in filt_rows.items():
    s = shift_summary(rows)
    s["n_contrasts_passing_gates"] = int(sum(r["ok"] for r in rows))
    s["young_eligible_total"] = int(sum(r["n_young_eligible"] for r in rows))
    s["ancient_eligible_total"] = int(sum(r["n_ancient_eligible"] for r in rows))
    s["p_young_all"] = md.summarize(rows, "p_young_all")["estimate"]
    s["p_anc_all"] = md.summarize(rows, "p_anc_all")["estimate"]
    s["p_anc_matched"] = md.summarize(rows, "p_anc_matched")["estimate"]
    okr = [r for r in rows if r["ok"]]
    s["gate_passing_only"] = shift_summary(okr) if len({r["family"] for r in okr}) >= 3 else None
    s["gate_failures"] = dict(n_matched=int(sum(r["n_matched"] < C["minimum_matched_young"] for r in rows)),
                              coverage=int(sum(r["coverage"] < C["minimum_young_coverage"] for r in rows)),
                              smd=int(sum(r["max_smd_after"] > C["maximum_smd"] for r in rows)))
    res["eligibility_rules"][name] = s
pd.DataFrame([dict(rule=n, **r) for n, rows in filt_rows.items() for r in rows]).to_csv(
    os.path.join(OUT, "eligibility_rules_contrasts.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ 2. main result, LOFO, sign test
main_rows = [r for r in filt_rows["registered: >=3 of all samples >=10"]]
main = shift_summary(main_rows)
res["main_reproduced"] = main
lofo = {}
for f in sorted(main["matched"]["families"]):
    lofo[f] = shift_summary(main_rows, drop=(f,))
res["lofo"] = lofo
k = main["shift"]["k"]
neg = main["shift"]["families_negative"]
res["sign_test"] = dict(negative=neg, families=k,
                        p_two_sided=float(stats.binomtest(neg, k, 0.5).pvalue))
# Wilcoxon signed-rank on the nine family shifts, exact
res["wilcoxon_signed_rank"] = dict(p_two_sided=float(stats.wilcoxon(list(main["shift"]["families"].values()),
                                                                    method="exact").pvalue))

# ------------------------------------------------------------------ 3. salt only
salt = [r for r in main_rows if r["stress"] == "salt"]
res["salt_only"] = shift_summary(salt)
res["salt_only"]["contrasts_by_family"] = dict(collections.Counter(r["family"] for r in salt))

# ------------------------------------------------------------------ 4. own versus independent controls
ib = json.load(open("results/matching_diagnostics/results/r3_independent_baseline_no_transgenic.json"))
fams5 = sorted(ib["same_control"]["matched"]["families"])
sh_same = {f: ib["same_control"]["matched"]["families"][f] - ib["same_control"]["unmatched"]["families"][f]
           for f in fams5}
sh_ind = {f: ib["independent_control"]["matched"]["families"][f] - ib["independent_control"]["unmatched"]["families"][f]
          for f in fams5}
diff = [sh_ind[f] - sh_same[f] for f in fams5]
res["independent_minus_own_shift"] = dict(md.t_interval(diff), families=dict(zip(fams5, diff)),
                                          shift_own=sh_same, shift_independent=sh_ind,
                                          retained_fraction=float(np.mean(list(sh_ind.values()))
                                                                  / np.mean(list(sh_same.values()))))

# ------------------------------------------------------------------ 5. length-normalized control expression
ln_rows = collections.defaultdict(list)
for cid, g in eff[eff.contrast_id.isin(MAIN) & (eff.eligible == 1)].groupby("contrast_id", sort=True):
    meta = contrast_meta(g)
    g = g.merge(feat, on=["species", "gene_id"])
    g["is_young"] = g.age_class == "young"
    g2 = g.copy()
    g2["control_mean"] = g2.control_mean / (g2.cds_length / 1000.0)
    for name, (gg, cv) in {"counts, control only": (g, ("control",)), "per kb, control only": (g2, ("control",)),
                           "per kb, all four": (g2, COVS)}.items():
        r = md.analyse(gg, C, cv)
        if r is not None:
            ln_rows[name].append(dict(meta, **r))
res["length_normalized_control"] = {n: shift_summary(rows) for n, rows in ln_rows.items()}

# ------------------------------------------------------------------ 6. induction by bin of control expression
CUTS = np.asarray(C["matching_cuts"]["control"], float)
BIN_LABELS = [f"{10 ** lo - 1:.0f}-{10 ** hi - 1:.0f}" if hi < 12 else f">{10 ** lo - 1:.0f}"
              for lo, hi in zip(CUTS[:-1], CUTS[1:])]


def binned(df, xcol):
    x = np.log10(1.0 + df[xcol].to_numpy(float))
    return np.clip(np.searchsorted(CUTS, x, side="right") - 1, 0, len(CUTS) - 2)


def bin_rows(df, xcol, meta):
    df = df.copy()
    df["bin"] = binned(df, xcol)
    df["ind"] = (df.log2fc >= C["induction_log2fc"]) & (df.padj <= C["fdr"])
    out = []
    for (b, young), h in df.groupby(["bin", "is_young"]):
        out.append(dict(meta, bin=int(b), age="young" if young else "ancient", n=len(h), induced=int(h.ind.sum()),
                        rate=float(h.ind.mean())))
    return out


def bin_summary(rows, min_n=10):
    d = pd.DataFrame(rows)
    out = []
    for (b, age), h in d.groupby(["bin", "age"]):
        hr = h[h.n >= min_n].to_dict("records")
        n_genes = int(h.n.sum())
        if not hr:
            out.append(dict(bin=b, label=BIN_LABELS[b], age=age, families=0, n_genes=n_genes))
            continue
        fm = md.family_means(hr, "rate")
        s = md.t_interval(list(fm.values())) if len(fm) >= 3 else dict(estimate=float(np.mean(list(fm.values()))),
                                                                       ci_low=np.nan, ci_high=np.nan, k=len(fm))
        out.append(dict(bin=b, label=BIN_LABELS[b], age=age, families=len(fm), n_genes=n_genes,
                        n_genes_in_contrasts_used=int(sum(r["n"] for r in hr)),
                        rate=s["estimate"], ci_low=s["ci_low"], ci_high=s["ci_high"]))
    return pd.DataFrame(out)


# control-group means for the independent version (identical across contrasts that share a control group)
ckey = {(cl, st): (cl, g.control_stratum.iloc[0])
        for (cl, st), g in design[design.arm == "treated"].groupby(["experiment_cluster", "stratum"])}
eff_all = eff_all.assign(ckey=[ckey.get((cl, st)) for cl, st in zip(eff_all.experiment_cluster, eff_all.stratum)])
cmeans = {}
for sp, gs in eff_all.groupby("species"):
    keys = sorted({k for k in gs.ckey if k is not None})
    if len(keys) > 1:
        cmeans[sp] = (keys, gs.groupby(["ckey", "gene_id"]).control_mean.first().unstack(0))
ckey_of = eff_all.groupby("contrast_id").ckey.first().to_dict()

res["by_eligibility_rule"] = {}
for tag, rule in (("registered", ELIG_KEEP[0]), ("controls_only", ELIG_KEEP[1])):
    el = pd.concat(ELIG[rule])
    base = eff[eff.contrast_id.isin(MAIN)].drop(columns=["padj"]).merge(el, on=["contrast_id", "gene_id"])
    brows_own, brows_ind, ib_same, ib_ind = [], [], [], []
    for cid, g in base.groupby("contrast_id", sort=True):
        meta = contrast_meta(g)
        sp = meta["species"]
        gg = g.merge(feat, on=["species", "gene_id"])
        gg["is_young"] = gg.age_class == "young"
        brows_own += bin_rows(gg, "control_mean", meta)
        if sp in cmeans:
            keys, cm = cmeans[sp]
            k_ = ckey_of[cid]
            gg["control_other"] = gg.gene_id.map(cm[[x for x in keys if x != k_]].mean(axis=1)).to_numpy(float)
            gi = gg[np.isfinite(gg.control_other)]
            brows_ind += bin_rows(gi, "control_other", meta)
            r = md.analyse(gg, C, COVS)
            r2 = md.analyse(gi.assign(control_mean=gi.control_other), C, COVS)
            if r is not None and r2 is not None:
                ib_same.append(dict(meta, **r))
                ib_ind.append(dict(meta, **r2))
    fo, fi = bin_summary(brows_own), bin_summary(brows_ind)
    fo.to_csv(os.path.join(OUT, f"fig4_own_controls_{tag}.tsv"), sep="\t", index=False)
    fi.to_csv(os.path.join(OUT, f"fig4_independent_controls_{tag}.tsv"), sep="\t", index=False)
    s_same, s_ind = shift_summary(ib_same), shift_summary(ib_ind)
    fams5 = sorted(s_same["shift"]["families"])
    d5 = [s_ind["shift"]["families"][f] - s_same["shift"]["families"][f] for f in fams5]
    res["by_eligibility_rule"][tag] = dict(own_control=s_same, independent_control=s_ind,
                                           independent_minus_own=md.t_interval(d5))
    print("==", tag, "own:", pp(s_same))
    print("==", tag, "independent:", pp(s_ind))
    print("==", tag, "indep-own:", {k: round(100 * v, 2) for k, v in md.t_interval(d5).items() if k != "k"})
    print(fo.round(3).to_string())
    print(fi.round(3).to_string())

json.dump(res, open(os.path.join(OUT, "review4_summary.json"), "w"), indent=1, default=float)

# ------------------------------------------------------------------ console digest
print("reproduction:", res["eligibility_reproduction"])
print("main:", pp(main))
for n, s in res["eligibility_rules"].items():
    print(f"{n:45s}", pp(s), "gates", s["n_contrasts_passing_gates"], s["gate_failures"], "young", s["young_eligible_total"])
    if s["gate_passing_only"]:
        print("      gate-passing only:", pp(s["gate_passing_only"]))
print("LOFO:")
for f, s in lofo.items():
    print(f"  -{f:14s}", pp(s))
print("sign test:", res["sign_test"], res["wilcoxon_signed_rank"])
print("salt:", pp(res["salt_only"]), res["salt_only"]["contrasts_by_family"])
x = res["independent_minus_own_shift"]
print("independent - own:", round(100 * x["estimate"], 2), round(100 * x["ci_low"], 2), round(100 * x["ci_high"], 2),
      "retained", round(x["retained_fraction"], 3))
for n, s in res["length_normalized_control"].items():
    print(f"{n:22s}", pp(s))
