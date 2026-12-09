#!/usr/bin/env python3
"""Revision 3 analyses (post-freeze, exploratory) on the corrected (stratified) and frozen effects tables.

1. Decomposition of the matching shift into (a) the composition of the young set (matched young genes versus all
   eligible young genes, both compared with all eligible ancient genes) and (b) the reference set (matched young
   genes compared with all eligible versus matched ancient genes); induction rate of excluded young genes.
2. Covariate variants: matching on each covariate alone, cumulative inclusion, and all covariates except control
   expression. The contrast set is fixed to the contrasts that pass the frozen gates with all four covariates.
3. Covariate balance (SMD) before and after matching, per contrast and summarized (Love plot data).
4. Continuous endpoint: matched difference in mean log2 fold change (clipped to +-10), same hierarchy.
5. Sensitivity: without Citrus sinensis (preharvest drought / postharvest storage design).
6. Young-class age boundary 70 (registered), 100 and 120 Ma (young plus intermediate genes whose deepest
   homologue node is at or below the boundary); gates re-applied.

Usage: revision3_analysis.py --features F --effects E --contract C --set {no_transgenic,pooled} --outdir DIR
"""
import argparse
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

COVS = ("control", "length", "gc", "mappability")


def t_interval(x):
    x = np.asarray(x, float)
    k = len(x)
    m = float(x.mean())
    se = float(x.std(ddof=1) / math.sqrt(k))
    q = stats.t.ppf(0.975, k - 1)
    p = float(2 * stats.t.sf(abs(m / se), k - 1)) if se > 0 else float("nan")
    return dict(estimate=m, ci_low=m - q * se, ci_high=m + q * se, p=p, k=k)


def family_means(rows, key):
    t = defaultdict(list)
    for r in rows:
        t[(r["family"], r["species"], r["cluster"])].append(r[key])
    sp = defaultdict(list)
    for (f, s, _), v in t.items():
        sp[(f, s)].append(np.mean(v))
    fam = defaultdict(list)
    for (f, _), v in sp.items():
        fam[f].append(np.mean(v))
    return {f: float(np.mean(v)) for f, v in fam.items()}


def summarize(rows, key, drop=()):
    fm = {f: v for f, v in family_means(rows, key).items() if f not in drop}
    out = t_interval(list(fm.values()))
    out["families"] = fm
    return out


def cell_keys(df, c, covs):
    key = np.zeros(len(df), dtype=np.int64)
    vals = {"control": np.log10(1.0 + df["control_mean"].to_numpy(float)),
            "length": np.log10(df["cds_length"].to_numpy(float)),
            "gc": df["gc"].to_numpy(float), "mappability": df["mappability"].to_numpy(float)}
    for name in covs:
        cuts = np.asarray(c["matching_cuts"][name], float)
        b = np.clip(np.searchsorted(cuts, vals[name], side="right") - 1, 0, len(cuts) - 2)
        key = key * 1000 + b
    return key, vals


def wmv(x, w):
    m = float(np.sum(x * w) / np.sum(w))
    return m, float(np.sum(w * (x - m) ** 2) / np.sum(w))


def smd(xy, xa, wa=None):
    wy = np.ones(len(xy))
    wa = np.ones(len(xa)) if wa is None else wa
    ym, yv = wmv(xy, wy)
    am, av = wmv(xa, wa)
    s = math.sqrt((yv + av) / 2.0)
    return (ym - am) / s if s > 0 else 0.0


def analyse(df, c, covs, young_mask_col="is_young"):
    """One contrast, one covariate set. Returns dict or None."""
    y = df[young_mask_col].to_numpy()
    a = (df["age_class"] == "ancient").to_numpy()
    ind = ((df["log2fc"].to_numpy(float) >= c["induction_log2fc"]) & (df["padj"].to_numpy(float) <= c["fdr"])).astype(float)
    lfc = np.clip(df["log2fc"].to_numpy(float), -10, 10)
    key, vals = cell_keys(df, c, covs)
    ky, ka = key[y], key[a]
    common = np.intersect1d(np.unique(ky), np.unique(ka))
    if len(common) == 0:
        return None
    in_y, in_a = np.isin(ky, common), np.isin(ka, common)
    # cell weights for ancient genes: n_young_cell / n_ancient_cell
    cy = pd.Series(ky[in_y]).value_counts()
    ca = pd.Series(ka[in_a]).value_counts()
    wa = (cy.reindex(ka[in_a]).to_numpy(float) / ca.reindex(ka[in_a]).to_numpy(float))
    iy, ia = ind[y], ind[a]
    ly, la = lfc[y], lfc[a]
    N = int(in_y.sum())
    r = dict(n_young=int(y.sum()), n_matched=N, coverage=N / max(1, y.sum()),
             p_young_all=iy.mean(), p_young_matched=iy[in_y].mean(),
             p_young_excluded=(iy[~in_y].mean() if (~in_y).any() else np.nan), n_excluded=int((~in_y).sum()),
             p_anc_all=ia.mean(), p_anc_matched=float(np.sum(ia[in_a] * wa) / np.sum(wa)),
             lfc_young_matched=ly[in_y].mean(), lfc_anc_matched=float(np.sum(la[in_a] * wa) / np.sum(wa)),
             lfc_young_all=ly.mean(), lfc_anc_all=la.mean())
    r["rd_unmatched"] = r["p_young_all"] - r["p_anc_all"]
    r["rd_composition"] = r["p_young_matched"] - r["p_anc_all"]  # matched young vs all ancient
    r["rd_matched"] = r["p_young_matched"] - r["p_anc_matched"]
    r["lfc_unmatched"] = r["lfc_young_all"] - r["lfc_anc_all"]
    r["lfc_matched"] = r["lfc_young_matched"] - r["lfc_anc_matched"]
    smds = {}
    for name in COVS:
        smds[name + "_before"] = smd(vals[name][y], vals[name][a])
        smds[name + "_after"] = smd(vals[name][y][in_y], vals[name][a][in_a], wa)
    r.update(smds)
    r["max_smd_after"] = max(abs(smds[n + "_after"]) for n in covs)
    r["ok"] = (N >= c["minimum_matched_young"] and r["coverage"] >= c["minimum_young_coverage"]
               and r["max_smd_after"] <= c["maximum_smd"])
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--effects", required=True)
    ap.add_argument("--contract", required=True)
    ap.add_argument("--set", default="no_transgenic")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    c = json.load(open(a.contract))
    f = pd.read_csv(a.features, sep="\t", usecols=["species", "gene_id", "age_class", "age_node", "cds_length", "gc",
                                                    "mappability", "include_primary"], dtype={"gene_id": str})
    f = f[(f.include_primary == 1) & f.age_class.isin(["young", "ancient", "intermediate"])].copy()
    node = f.age_node.str.extract(r"^(\d+)Ma")[0].astype(float)
    f["young70"] = f.age_class == "young"
    f["young100"] = f.young70 | ((f.age_class == "intermediate") & (node <= 100))
    f["young120"] = f.young70 | ((f.age_class == "intermediate") & (node <= 120))
    f = f[f.young120 | (f.age_class == "ancient")].drop(columns=["age_node", "include_primary"])
    cols = ["species", "gene_id", "contrast_id", "experiment_cluster", "taxonomic_family", "control_mean", "log2fc",
            "padj", "eligible"]
    hdr = pd.read_csv(a.effects, sep="\t", nrows=0).columns
    if "stratum" in hdr:
        cols.append("stratum")
    e = pd.read_csv(a.effects, sep="\t", usecols=cols, dtype={"gene_id": str}, na_values=["NA"])
    if a.set == "no_transgenic" and "stratum" in e:
        e = e[e.stratum != "GmACO9_OE"]
    df = e[e.eligible == 1].merge(f, on=["species", "gene_id"], how="inner")

    variants = {"all4": COVS, "control_only": ("control",), "length_only": ("length",), "gc_only": ("gc",),
                "mappability_only": ("mappability",), "cum_control_length": ("control", "length"),
                "cum_control_length_gc": ("control", "length", "gc"), "no_control": ("length", "gc", "mappability")}
    rows = defaultdict(list)
    age_rows = defaultdict(list)
    for (sp, cid), g in df.groupby(["species", "contrast_id"], sort=True):
        meta = dict(species=sp, contrast=cid, cluster=g.experiment_cluster.iloc[0], family=g.taxonomic_family.iloc[0])
        base = g[g.young70 | (g.age_class == "ancient")].copy()
        base["is_young"] = base.young70
        main_r = analyse(base, c, COVS)
        if main_r is None:
            continue
        for name, cv in variants.items():
            r = analyse(base, c, cv) if name != "all4" else main_r
            if r is not None:
                rows[name].append(dict(meta, main_ok=main_r["ok"], **r))
        for cut in ("young70", "young100", "young120"):
            gg = g[g[cut] | (g.age_class == "ancient")].copy()
            gg["is_young"] = gg[cut]
            r = analyse(gg, c, COVS)
            if r is not None:
                age_rows[cut].append(dict(meta, **r))

    res = {}
    main_ok = [r for r in rows["all4"] if r["ok"]]
    ok_set = {r["contrast"] for r in main_ok}
    res["n_contrasts_main"] = len(ok_set)
    # 1. decomposition and continuous endpoint on the main contrast set
    dec = {}
    for key in ("rd_unmatched", "rd_composition", "rd_matched", "lfc_unmatched", "lfc_matched",
                "p_young_all", "p_young_matched", "p_young_excluded", "p_anc_all", "p_anc_matched"):
        rr = [r for r in main_ok if not (isinstance(r[key], float) and math.isnan(r[key]))]
        dec[key] = summarize(rr, key)
    fam_u, fam_c, fam_m = (dec[k]["families"] for k in ("rd_unmatched", "rd_composition", "rd_matched"))
    fams = sorted(fam_m)
    dec["shift_total"] = t_interval([fam_m[x] - fam_u[x] for x in fams])
    dec["shift_composition"] = t_interval([fam_c[x] - fam_u[x] for x in fams])
    dec["shift_reference"] = t_interval([fam_m[x] - fam_c[x] for x in fams])
    for k in ("shift_total", "shift_composition", "shift_reference"):
        vals = {x: (fam_m if k != "shift_composition" else fam_c)[x] - (fam_u if k != "shift_reference" else fam_c)[x]
                for x in fams}
        dec[k]["families_negative"] = int(sum(v < 0 for v in vals.values()))
    fl_u, fl_m = dec["lfc_unmatched"]["families"], dec["lfc_matched"]["families"]
    dec["lfc_shift"] = t_interval([fl_m[x] - fl_u[x] for x in fams])
    res["decomposition"] = dec
    # 2. covariate variants on the fixed contrast set
    cv = {}
    for name in variants:
        rr = [r for r in rows[name] if r["contrast"] in ok_set]
        s_m, s_u = summarize(rr, "rd_matched"), summarize(rr, "rd_unmatched")
        sh = t_interval([s_m["families"][x] - s_u["families"][x] for x in s_m["families"]])
        cv[name] = dict(covariates=list(variants[name]), matched=s_m, shift=sh,
                        mean_abs_smd_after={n: float(np.mean([abs(r[n + "_after"]) for r in rr])) for n in COVS})
    res["covariate_variants"] = cv
    # 3. balance
    res["balance"] = {n: dict(before=float(np.mean([r[n + "_before"] for r in main_ok])),
                              after=float(np.mean([r[n + "_after"] for r in main_ok])),
                              max_abs_after=float(np.max([abs(r[n + "_after"]) for r in main_ok]))) for n in COVS}
    # 5. without Citrus
    s_m = summarize(main_ok, "rd_matched", drop=("Rutaceae",))
    s_u = summarize(main_ok, "rd_unmatched", drop=("Rutaceae",))
    res["without_citrus"] = dict(matched=s_m, unmatched=s_u,
                                 shift=t_interval([s_m["families"][x] - s_u["families"][x] for x in s_m["families"]]))
    # 6. age boundaries (gates re-applied)
    ab = {}
    for cut, rr in age_rows.items():
        ok = [r for r in rr if r["ok"]]
        s_m, s_u = summarize(ok, "rd_matched"), summarize(ok, "rd_unmatched")
        ab[cut] = dict(n_contrasts=len(ok), n_young_matched=int(sum(r["n_matched"] for r in ok)), matched=s_m,
                       unmatched=s_u, shift=t_interval([s_m["families"][x] - s_u["families"][x] for x in s_m["families"]]))
    res["age_boundary"] = ab
    pd.DataFrame(main_ok).to_csv(os.path.join(a.outdir, f"r3_contrasts_{a.set}.tsv"), sep="\t", index=False)
    json.dump(res, open(os.path.join(a.outdir, f"r3_summary_{a.set}.json"), "w"), indent=1, default=float)


if __name__ == "__main__" and not os.environ.get("R3_INDEPENDENT"):
    main()


# ---------------------------------------------------------------------------------------------------------------
# 7. Independent baseline: match on control expression measured in a DIFFERENT control group of the same study
#    (other tissue, other time or other genotype), so that the matching covariate shares no samples with the
#    log2 fold change. Possible for species whose study has more than one control group.
def independent_baseline(features, effects, design, contract, outdir, tag):
    c = json.load(open(contract))
    d = pd.read_csv(design, sep="\t")
    ctrl_key = {}
    for (cl, st), g in d[d.arm == "treated"].groupby(["experiment_cluster", "stratum"]):
        ctrl_key[(cl, st)] = (cl, g.control_stratum.iloc[0])
    f = pd.read_csv(features, sep="\t", usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability",
                                                  "include_primary"], dtype={"gene_id": str})
    f = f[(f.include_primary == 1) & f.age_class.isin(["young", "ancient"])].drop(columns="include_primary")
    e = pd.read_csv(effects, sep="\t", usecols=["species", "gene_id", "contrast_id", "experiment_cluster",
                                                 "taxonomic_family", "control_mean", "log2fc", "padj", "eligible",
                                                 "stratum"], dtype={"gene_id": str}, na_values=["NA"])
    e["ckey"] = [ctrl_key.get((cl, st)) for cl, st in zip(e.experiment_cluster, e.stratum)]
    rows_std, rows_ind = [], []
    for sp, gs in e.groupby("species"):
        keys = sorted({k for k in gs.ckey if k is not None})
        if len(keys) < 2:
            continue
        # one control mean per gene and control group (identical across contrasts sharing that control)
        cm = gs.groupby(["ckey", "gene_id"]).control_mean.first().unstack(0)
        for cid, g in gs[gs.stratum != "GmACO9_OE"].groupby("contrast_id"):
            k = g.ckey.iloc[0]
            others = [x for x in keys if x != k]
            ind = cm[others].mean(axis=1)
            g = g[g.eligible == 1].merge(f, on=["species", "gene_id"])
            g["is_young"] = g.age_class == "young"
            meta = dict(species=sp, contrast=cid, cluster=g.experiment_cluster.iloc[0], family=g.taxonomic_family.iloc[0])
            r = analyse(g, c, COVS)
            if r is None or not r["ok"]:
                continue
            rows_std.append(dict(meta, **r))
            g2 = g.copy()
            g2["control_mean"] = g2.gene_id.map(ind).to_numpy(float)
            g2 = g2[np.isfinite(g2.control_mean)]
            r2 = analyse(g2, c, COVS)
            if r2 is not None:
                rows_ind.append(dict(meta, **r2))
    out = {}
    for name, rr in (("same_control", rows_std), ("independent_control", rows_ind)):
        s_m, s_u = summarize(rr, "rd_matched"), summarize(rr, "rd_unmatched")
        out[name] = dict(n_contrasts=len(rr), matched=s_m, unmatched=s_u,
                         shift=t_interval([s_m["families"][x] - s_u["families"][x] for x in s_m["families"]]),
                         max_abs_smd_control_after=float(np.max([abs(r["control_after"]) for r in rr])))
    json.dump(out, open(os.path.join(outdir, f"r3_independent_baseline_{tag}.json"), "w"), indent=1, default=float)
    return out


if __name__ == "__main__" and os.environ.get("R3_INDEPENDENT"):
    import sys as _s
    a = dict(zip(_s.argv[1::2], _s.argv[2::2]))
    independent_baseline(a["--features"], a["--effects"], a["--design"], a["--contract"], a["--outdir"], "no_transgenic")
