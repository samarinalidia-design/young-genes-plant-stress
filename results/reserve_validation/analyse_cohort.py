#!/usr/bin/env python3
"""Analysis driver for PLAN.md (reserve validation, discovery check, tximport check). Run inside the scientific image
(R with DESeq2 and tximport), from the repository root, after run_quant.py.

  python results/reserve_validation/analyse_cohort.py --cohort reserve   --derived results/derived/reserve
  python results/reserve_validation/analyse_cohort.py --cohort discovery --derived results/derived/discovery
  python results/reserve_validation/analyse_cohort.py --tximport --derived results/derived/tximport_check

Steps for --cohort: design from the cohort manifest (one contrast per stress and control_group), DESeq2 per contrast
with the frozen effects_from_counts.R (rederive_strata.py, mode strata), control-sample eligibility
(make_effects.py), the pre-specified 2 x 2 analysis and predictions H1-H5 (predictions.py).
Steps for --tximport: per contrast of the three studies, tx_effects.R on the kept quant.sf files; both eligibility
rules applied; the same 2 x 2 table computed and compared with the current pipeline (summed counts).
"""
import argparse
import collections
import glob
import importlib.util
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
F = "results/protocol/frozen_inputs/features.tsv.gz"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def design_from_manifest(cohort):
    c = pd.read_csv("results/protocol/frozen_inputs/cohort_manifest.tsv", sep="\t", dtype=str)
    c = c[c.cohort == cohort].copy()
    ctrl_groups = set(c[c.stress == "control"].control_group)
    rows = []
    for r in c.itertuples():
        arm = "control" if r.stress == "control" else "treated"
        cg = r.control_group
        rows.append(dict(run_accession=r.run_accession, biological_unit=r.biological_unit, species=r.species,
                         study_id=r.study_id, experiment_cluster=r.experiment_cluster,
                         taxonomic_family=r.taxonomic_family, condition=r.stress, arm=arm, stratum=cg,
                         tissue=r.tissue, genotype=r.genotype, control_stratum=cg if cg in ctrl_groups else ""))
    return pd.DataFrame(rows)


def run(cmd):
    print("+", " ".join(cmd), flush=True)
    p = subprocess.run(cmd)
    if p.returncode:
        sys.exit(f"failed: {cmd[:3]}")


def cohort_mode(a):
    out = os.path.join(OUT, a.cohort)
    os.makedirs(out, exist_ok=True)
    d = design_from_manifest(a.cohort)
    dpath = os.path.join(out, "design.tsv")
    d.to_csv(dpath, sep="\t", index=False)
    eff = os.path.join(out, "effects_registered.tsv")
    run([sys.executable, "results/per_level_contrasts/rederive_strata.py", "--mode", "strata", "--design", dpath,
         "--features", F, "--derived", a.derived, "--rscript", "results/protocol/frozen_inputs/effects_from_counts.R",
         "--rscript-bin", "Rscript", "--workdir", os.path.join(out, "work"), "--out", eff, "--jobs", str(a.jobs)])
    run(["gzip", "-f", eff])
    run([sys.executable, "results/eligibility_controls/make_effects.py", "--mode", "strata", "--threshold", "10",
         "--effects", eff + ".gz", "--out", os.path.join(out, "effects_controls.tsv.gz"), "--design", dpath,
         "--derived", a.derived])
    pr = load("pr", os.path.join(HERE, "predictions.py"))
    res = pr.analyse(eff + ".gz", os.path.join(out, "effects_controls.tsv.gz"), out)
    json.dump(res, open(os.path.join(out, "predictions.json"), "w"), indent=1, default=float)


def tximport_mode(a):
    rs = load("rs", "results/per_level_contrasts/rederive_strata.py")
    out = os.path.join(OUT, "tximport")
    os.makedirs(out, exist_ok=True)
    design = pd.read_csv("results/per_level_contrasts/design/design_corrected.tsv", sep="\t", dtype=str)
    feats = pd.read_csv(F, sep="\t", usecols=["species", "gene_id"], dtype=str)
    universe = {sp: set(g.gene_id) for sp, g in feats.groupby("species")}
    quant = {os.path.basename(os.path.dirname(p)): os.path.dirname(p)
             for p in glob.glob(os.path.join(a.derived, "*", "files", "quant", "*", "quant.sf"))}
    parts = []
    for j in rs.plan(design, "strata"):
        ids = j["ctrl"] + j["treat"]
        if not all(i in quant for i in ids) or j["stratum"] == "GmACO9_OE":
            continue
        sp = j["species"].replace(" ", "_")
        t2g = pd.read_csv(os.path.join(quant[ids[0]], "tx2gene.tsv"), sep="\t", header=None, names=["tx", "gene"],
                          dtype=str)
        _, _, mp = rs.best_crosswalk(sorted(set(t2g.gene)), universe[sp])
        t2g["gene"] = t2g.gene.map(mp)
        w = os.path.join(out, "work", j["cid"])
        os.makedirs(w, exist_ok=True)
        t2g.dropna().to_csv(os.path.join(w, "tx2gene.tsv"), sep="\t", header=False, index=False)
        pd.DataFrame(dict(sample_id=ids, condition=["control"] * len(j["ctrl"]) + ["treated"] * len(j["treat"]),
                          quant=[os.path.join(quant[i], "quant.sf") for i in ids])).to_csv(
            os.path.join(w, "samples.tsv"), sep="\t", index=False)
        json.dump({"contrast_id": j["cid"]}, open(os.path.join(w, "contrast.json"), "w"))
        run(["Rscript", os.path.join(HERE, "tx_effects.R"), os.path.join(w, "samples.tsv"),
             os.path.join(w, "tx2gene.tsv"), os.path.join(w, "contrast.json"), os.path.join(w, "effects.tsv")])
        e = pd.read_csv(os.path.join(w, "effects.tsv"), sep="\t", dtype={"gene_id": str}, na_values=["NA"])
        e["species"], e["experiment_cluster"], e["taxonomic_family"], e["stress"], e["stratum"] = (
            sp, j["cluster"], j["family"], j["stress"], j["stratum"])
        parts.append(e)
    e = pd.concat(parts)
    fin = np.isfinite(e.log2fc) & np.isfinite(e.lfc_se) & np.isfinite(e.pvalue)
    tabs = {}
    for name, el in (("registered", (e.n_all_ge10 >= 3) & fin), ("controls", (e.n_ctrl_ge10 >= 3) & fin)):
        x = e.copy()
        x["eligible"] = el.astype(int)
        x["padj"] = np.nan
        for cid, idx in x[x.eligible == 1].groupby("contrast_id").groups.items():
            p = x.loc[idx, "pvalue"].to_numpy()
            o = np.argsort(p)
            q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
            qq = np.empty(len(p)); qq[o] = np.minimum(q, 1)
            x.loc[idx, "padj"] = qq
        path = os.path.join(out, f"effects_tximport_{name}.tsv.gz")
        x.to_csv(path, sep="\t", index=False)
        tabs[name] = path
    pr = load("pr", os.path.join(HERE, "predictions.py"))
    res = {"tximport": pr.analyse(tabs["registered"], tabs["controls"], out)}
    cids = set(e.contrast_id)
    cur_reg = "results/per_level_contrasts/effects/effects_strata.tsv.gz"
    cur_ctl = "results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz"
    res["current_pipeline"] = pr.analyse(cur_reg, cur_ctl, os.path.join(out, "current"), contrasts=cids)
    cur = pd.read_csv(cur_reg, sep="\t", usecols=["species", "gene_id", "contrast_id", "log2fc"], dtype={"gene_id": str})
    m = e.merge(cur, on=["species", "gene_id", "contrast_id"], suffixes=("_tx", "_cur")).dropna(
        subset=["log2fc_tx", "log2fc_cur"])
    res["lfc_spearman_per_contrast"] = {c: float(stats.spearmanr(g.log2fc_tx, g.log2fc_cur)[0])
                                        for c, g in m.groupby("contrast_id")}
    json.dump(res, open(os.path.join(out, "tximport_comparison.json"), "w"), indent=1, default=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", choices=("reserve", "discovery"))
    ap.add_argument("--tximport", action="store_true")
    ap.add_argument("--derived", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    tximport_mode(a) if a.tximport else cohort_mode(a)


if __name__ == "__main__":
    main()
