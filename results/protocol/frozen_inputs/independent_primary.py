#!/usr/bin/env python3
"""Independent recomputation of the registered primary estimate (no import of the reference estimator).

Command line (fixed by the controller): --features F --effects E --contract C --out O
Writes {"estimate": <float or null>} to O.  Own code: matching cells, gate, hierarchy of means.
Estimate = mean over taxonomic families of (mean over species of (mean over experiment
clusters of (mean over contrasts of the standardized induction risk difference))), using only
contrasts that pass the overlap gate; null only if no contrast passes (families below the
registered minimum still give the point estimate, as in the reference, which flags status).
"""
import argparse
import json
import math
import sys
from collections import defaultdict

import numpy as np
import pandas as pd


def load(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def wmv(x, w):
    m = float(np.sum(x * w) / np.sum(w))
    v = float(np.sum(w * (x - m) ** 2) / np.sum(w))
    return m, v


def one_contrast(df, c):
    cm = df["control_mean"].to_numpy(float)
    covs = {
        "control": np.log10(1.0 + cm),
        "length": np.log10(df["cds_length"].to_numpy(float)),
        "gc": df["gc"].to_numpy(float),
        "mappability": df["mappability"].to_numpy(float),
    }
    key = np.zeros(len(df), dtype=np.int64)
    for name in ("control", "length", "gc", "mappability"):
        cuts = np.asarray(c["matching_cuts"][name], float)
        b = np.clip(np.searchsorted(cuts, covs[name], side="right") - 1, 0, len(cuts) - 2)
        key = key * 1000 + b
    lfc = df["log2fc"].to_numpy(float)
    padj = df["padj"].to_numpy(float)
    induced = ((lfc >= c["induction_log2fc"]) & (padj <= c["fdr"])).astype(float)
    young = (df["age_class"] == "young").to_numpy()
    anc = (df["age_class"] == "ancient").to_numpy()
    n_young_total = int(young.sum())
    ky, kc = key[young], key[anc]
    cells_y, inv_y, cnt_y = np.unique(ky, return_inverse=True, return_counts=True)
    cells_a, inv_a, cnt_a = np.unique(kc, return_inverse=True, return_counts=True)
    ind_y = np.bincount(inv_y, weights=induced[young], minlength=len(cells_y))
    ind_a = np.bincount(inv_a, weights=induced[anc], minlength=len(cells_a))
    common = np.intersect1d(cells_y, cells_a)
    if len(common) == 0:
        return None
    iy = np.searchsorted(cells_y, common)
    ia = np.searchsorted(cells_a, common)
    ny, na = cnt_y[iy].astype(float), cnt_a[ia].astype(float)
    n_matched = ny.sum()
    rd = (ind_y[iy].sum() - (ny * ind_a[ia] / na).sum()) / n_matched
    # weights for balance: young 1, ancient ny/na of its cell
    wcell_a = dict(zip(common.tolist(), (ny / na).tolist()))
    in_y = np.isin(ky, common)
    in_a = np.isin(kc, common)
    wa = np.array([wcell_a[k] for k in kc[in_a].tolist()], float)
    wy = np.ones(int(in_y.sum()))
    smds = []
    for name in ("control", "length", "gc", "mappability"):
        xv = covs[name][young][in_y]
        xa = covs[name][anc][in_a]
        ym, yv = wmv(xv, wy)
        am, av = wmv(xa, wa)
        scale = math.sqrt((yv + av) / 2.0)
        smds.append(abs(ym - am) / scale if scale > 0 else (0.0 if ym == am else math.inf))
    ok = (n_matched >= c["minimum_matched_young"]
          and n_matched / n_young_total >= c["minimum_young_coverage"]
          and max(smds) <= c["maximum_smd"])
    return rd if ok else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--effects", required=True)
    ap.add_argument("--contract", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    c = json.load(open(a.contract))
    feats = load(a.features)
    feats = feats.loc[(feats["include_primary"] == "1") & feats["age_class"].isin(["young", "ancient"]),
                      ["species", "gene_id", "age_class", "cds_length", "gc", "mappability"]]
    eff = load(a.effects)
    eff = eff.loc[eff["eligible"] == "1"]
    df = eff.merge(feats, on=["species", "gene_id"], how="inner", validate="many_to_one")
    rows = []
    for (sp, cid), g in df.groupby(["species", "contrast_id"], sort=True):
        rd = one_contrast(g, c)
        if rd is not None:
            rows.append((g["taxonomic_family"].iloc[0], sp, g["experiment_cluster"].iloc[0], rd))
    estimate = None
    if rows:
        t = defaultdict(list)
        for fam, sp, cl, rd in rows:
            t[(fam, sp, cl)].append(rd)
        by_sp = defaultdict(list)
        for (fam, sp, cl), v in t.items():
            by_sp[(fam, sp)].append(float(np.mean(v)))
        by_fam = defaultdict(list)
        for (fam, sp), v in by_sp.items():
            by_fam[fam].append(float(np.mean(v)))
        fam_means = [float(np.mean(by_fam[f])) for f in sorted(by_fam)]
        # the reference reports the point estimate even when families < minimum
        # (status INSUFFICIENT_LINEAGES, no interval); the estimate itself is not nulled.
        if len(fam_means) >= 1:
            estimate = float(np.mean(fam_means))
    json.dump({"estimate": estimate}, open(a.out, "w"))
    print("independent estimate:", estimate, file=sys.stderr)


if __name__ == "__main__":
    main()
