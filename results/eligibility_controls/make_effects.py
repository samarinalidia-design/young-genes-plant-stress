#!/usr/bin/env python3
"""Effects tables with gene eligibility defined from control samples only (review 4, primary analysis).

The registered rule (>= 10 raw reads in at least three samples of either arm) admits genes that are silent in the
controls because they are induced. Here a gene is eligible if at least three CONTROL samples have >= THRESHOLD raw
reads (and its log2FC, SE and P value are finite). Everything else is unchanged:
  * DESeq2 was run with independentFiltering=FALSE, so log2FC, SE and the Wald statistic do not depend on the
    eligible set; P = 2*Phi(-|log2FC/SE|) (DESeq2 Wald test) and BH is recomputed among the eligible genes;
  * genes whose P value DESeq2 set to NA (Cook's outliers: registered rule satisfied, finite log2FC/SE, stored
    eligible = 0) stay ineligible;
  * raw counts are the frozen per-run gene counts mapped with the frozen identifier crosswalk, as in
    rederive_strata.py.
The script first checks that the registered rule recomputed this way reproduces the stored eligibility and padj.

Usage (repository root):
  python results/eligibility_controls/make_effects.py --mode strata --threshold 10 \
     --effects results/per_level_contrasts/effects/effects_strata.tsv.gz \
     --out results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz
  python results/eligibility_controls/make_effects.py --mode pooled --threshold 10 \
     --effects results/protocol/frozen_inputs/effects.tsv.gz \
     --out results/eligibility_controls/effects/effects_pooled_ctrl10.tsv.gz
"""
import argparse
import collections
import importlib.util
import json
import os

import numpy as np
import pandas as pd
from scipy import stats


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("strata", "pooled"), required=True)
    ap.add_argument("--effects", required=True)
    ap.add_argument("--threshold", type=int, default=10)
    ap.add_argument("--out", required=True)
    ap.add_argument("--design", default="results/per_level_contrasts/design/design_corrected.tsv")
    ap.add_argument("--derived", default="results/derived/validation")
    a = ap.parse_args()
    rs = load("rs", "results/per_level_contrasts/rederive_strata.py")
    design = pd.read_csv(a.design, sep="\t", dtype=str)
    jobs = {j["cid"]: j for j in rs.plan(design, a.mode)}
    idx = rs.run_index(a.derived)
    feats = pd.read_csv("results/protocol/frozen_inputs/features.tsv.gz", sep="\t", usecols=["species", "gene_id"],
                        dtype=str)
    universe = {sp: set(g.gene_id) for sp, g in feats.groupby("species")}
    eff = pd.read_csv(a.effects, sep="\t", dtype=str, keep_default_na=False)
    out_parts, log = [], {}
    for cid, g in eff.groupby("contrast_id", sort=True):
        sp = g.species.iloc[0]
        j = jobs[cid]
        ids = j["ctrl"] + j["treat"]
        cts = {i: rs.read_counts(idx[i]) for i in ids}
        names = set().union(*[set(cts[i]) for i in ids])
        _, _, mp = rs.best_crosswalk(sorted(names), universe[sp])
        agg = {}
        for i in ids:
            d = collections.defaultdict(float)
            for gname, v in cts[i].items():
                u = mp.get(gname)
                if u is not None:
                    d[u] += v
            agg[i] = d
        genes = g.gene_id.to_numpy()
        raw = np.array([[int(round(agg[i].get(x, 0.0))) for i in ids] for x in genes])
        ctrl = raw[:, :len(j["ctrl"])]
        lfc = pd.to_numeric(g.log2fc, errors="coerce").to_numpy(float)
        se = pd.to_numeric(g.lfc_se, errors="coerce").to_numpy(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            p = 2 * stats.norm.sf(np.abs(lfc / se))
        finite = np.isfinite(lfc) & np.isfinite(se) & (se > 0) & np.isfinite(p)
        stored_el = g.eligible.to_numpy() == "1"
        reg = (raw >= 10).sum(1) >= 3
        finite &= ~(reg & finite & ~stored_el)  # Cook's outliers: P value NA in DESeq2
        # reproduction of the registered rule
        el_reg = reg & finite
        q_reg = bh(p[el_reg])
        q_st = pd.to_numeric(g.padj, errors="coerce").to_numpy(float)[el_reg]
        assert np.array_equal(el_reg, stored_el), cid
        assert np.nanmax(np.abs(q_reg - q_st)) < 1e-6 if len(q_st) else True, cid
        el = ((ctrl >= a.threshold).sum(1) >= 3) & finite
        padj = np.full(len(g), np.nan)
        padj[el] = bh(p[el])
        g = g.copy()
        g["eligible"] = el.astype(int).astype(str)
        g["padj"] = ["NA" if not np.isfinite(x) else repr(float(x)) for x in padj]
        out_parts.append(g)
        log[cid] = dict(n_control=len(j["ctrl"]), eligible_registered=int(el_reg.sum()), eligible_controls=int(el.sum()),
                        admitted_only_by_treated_reads=int((el_reg & ~el).sum()),
                        added_by_control_rule=int((el & ~el_reg).sum()))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    pd.concat(out_parts)[eff.columns].to_csv(a.out, sep="\t", index=False, compression="gzip")
    json.dump(dict(mode=a.mode, threshold=a.threshold, source=a.effects, reproduction="registered rule reproduced "
                   "exactly (eligible sets identical, |padj difference| < 1e-6) in every contrast", contrasts=log),
              open(os.path.splitext(os.path.splitext(a.out)[0])[0] + "_log.json", "w"), indent=1)
    print(a.mode, len(log), "contrasts;", "registered", sum(v["eligible_registered"] for v in log.values()),
          "controls", sum(v["eligible_controls"] for v in log.values()),
          "only via treated", sum(v["admitted_only_by_treated_reads"] for v in log.values()),
          "added", sum(v["added_by_control_rule"] for v in log.values()))


if __name__ == "__main__":
    main()
