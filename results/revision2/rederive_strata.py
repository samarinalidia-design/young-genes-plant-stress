#!/usr/bin/env python3
"""Re-derive DESeq2 effects for the validation cohort with time, dose and genotype strata restored
(post-freeze, revision 2). Uses the frozen per-run gene counts, the frozen identifier crosswalk rule and the frozen
DESeq2 script (effects_from_counts.R) unchanged; only the sample grouping differs.

Modes
  --mode pooled  : the 24 frozen contrasts (all treated samples of a stress against the cluster controls), to check
                   that the local R/DESeq2 reproduces the frozen effects table.
  --mode strata  : one contrast per treated stratum against its control stratum (design_corrected.tsv).

Usage: rederive_strata.py --mode M --design design_corrected.tsv --features features.tsv.gz --derived DIR
       --rscript effects_from_counts.R --rscript-bin Rscript --workdir W --out effects.tsv [--jobs N]
"""
import argparse
import collections
import concurrent.futures as cf
import glob
import gzip
import json
import os
import re
import subprocess

import pandas as pd

HEADER = ["species", "gene_id", "contrast_id", "study_id", "experiment_cluster", "taxonomic_family", "stress",
          "control_mean", "log2fc", "lfc_se", "padj", "eligible"]


def variants(g):
    return {"identity": g, "strip_gene_prefix": re.sub(r"^gene[:_-]", "", g),
            "strip_version": re.sub(r"\.\d+$", "", g), "lower": g.lower()}


def best_crosswalk(ids, universe):  # identical to frozen derive_effects.py
    low = {x.lower(): x for x in universe}
    best = None
    for name in ("identity", "strip_gene_prefix", "strip_version", "lower"):
        mp = {}
        for g in ids:
            v = variants(g)[name]
            u = low.get(v) if name == "lower" else (v if v in universe else None)
            if u is not None:
                mp[g] = u
        if best is None or len(mp) > len(best[2]):
            best = (name, len(mp), mp)
    return best


def run_index(derived):
    idx = {}
    for rec in glob.glob(os.path.join(derived, "*", "receipt.json")):
        u = json.load(open(rec))["unit"]
        f = glob.glob(os.path.join(os.path.dirname(rec), "files", "quant", "*", "gene_counts.tsv*"))
        if f:
            idx[u] = f[0]
    return idx


def read_counts(path):
    op = gzip.open if path.endswith(".gz") else open
    d = {}
    with op(path, "rt") as fh:
        next(fh)
        for l in fh:
            g, n, _ = l.rstrip("\n").split("\t")
            d[g] = float(n)
    return d


def plan(design, mode):
    out = []
    for (sp, cl), g in design.groupby(["species", "experiment_cluster"], sort=True):
        fam, study = g.taxonomic_family.iloc[0], g.study_id.iloc[0]
        for stress in sorted(set(g.condition) - {"control"}):
            t = g[g.condition == stress]
            if mode == "pooled":
                c = g[g.arm == "control"]
                out.append(dict(species=sp, cluster=cl, family=fam, study=study, stress=stress, stratum="pooled",
                                cid=f"{cl}_{stress}", ctrl=list(c.run_accession), treat=list(t.run_accession)))
                continue
            for st, ts in t.groupby("stratum", sort=True):
                cs = ts.control_stratum.iloc[0]
                c = g[(g.arm == "control") & (g.stratum == cs)]
                out.append(dict(species=sp, cluster=cl, family=fam, study=study, stress=stress, stratum=st,
                                cid=f"{cl}_{stress}__{st}", ctrl=list(c.run_accession), treat=list(ts.run_accession)))
    return out


def one(job, universe, idx, a):
    ids = job["ctrl"] + job["treat"]
    if len(job["ctrl"]) < 3 or len(job["treat"]) < 3:
        return job["cid"], None, "fewer than 3 units per arm"
    cts = {i: read_counts(idx[i]) for i in ids}
    names = set().union(*[set(cts[i]) for i in ids])
    U = universe[job["species"].replace(" ", "_")]
    method, n, mp = best_crosswalk(sorted(names), U)
    if n / max(1, len(names)) < 0.9:
        return job["cid"], None, "crosswalk below 0.9"
    genes = sorted(U)
    agg = {}
    for i in ids:
        d = collections.defaultdict(float)
        for g, v in cts[i].items():
            u = mp.get(g)
            if u is not None:
                d[u] += v
        agg[i] = d
    w = os.path.join(a.workdir, job["cid"])
    os.makedirs(w, exist_ok=True)
    cp, sp_, cj, ep = (os.path.join(w, x) for x in ("counts.tsv", "samples.tsv", "contrast.json", "effects.tsv"))
    with open(cp, "w") as o:
        o.write("gene_id\t" + "\t".join(ids) + "\n")
        for g in genes:
            o.write(g + "\t" + "\t".join(str(int(round(agg[i].get(g, 0.0)))) for i in ids) + "\n")
    cset = set(job["ctrl"])
    with open(sp_, "w") as o:
        o.write("sample_id\tbiological_unit\tcondition\tbatch\tspecies\ttissue\tgenotype\ttime_hours\n")
        for i in ids:
            o.write("\t".join([i, i, "control" if i in cset else "treated", "b1", job["species"].replace(" ", "_"),
                               "t", "g", job["stratum"]]) + "\n")
    json.dump({"control": "control", "treatment": "treated", "contrast_id": job["cid"], "study_id": job["study"],
               "experiment_cluster": job["cluster"], "taxonomic_family": job["family"], "stress": job["stress"]},
              open(cj, "w"))
    p = subprocess.run([a.rscript_bin, a.rscript, cp, sp_, a.species_features, cj, ep], capture_output=True, text=True)
    os.remove(cp)
    if p.returncode != 0:
        return job["cid"], None, "DESeq2 failed: " + p.stderr[-300:]
    return job["cid"], ep, "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["pooled", "strata"], required=True)
    ap.add_argument("--design", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--derived", required=True)
    ap.add_argument("--rscript", required=True)
    ap.add_argument("--rscript-bin", default="Rscript")
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)
    design = pd.read_csv(a.design, sep="\t", dtype=str)
    feats = pd.read_csv(a.features, sep="\t", usecols=["species", "gene_id"], dtype=str)
    a.species_features = os.path.join(a.workdir, "features_ids.tsv")
    feats.to_csv(a.species_features, sep="\t", index=False)
    universe = {sp: set(g.gene_id) for sp, g in feats.groupby("species")}
    idx = run_index(a.derived)
    jobs = plan(design, a.mode)
    log = {}
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: one(j, universe, idx, a), jobs))
    meta = {j["cid"]: j for j in jobs}
    with open(a.out, "w") as o:
        o.write("\t".join(HEADER + ["stratum", "n_control", "n_treated"]) + "\n")
        for cid, ep, status in sorted(res):
            log[cid] = status
            if ep is None:
                continue
            j = meta[cid]
            e = pd.read_csv(ep, sep="\t", dtype=str, keep_default_na=False)
            e["stratum"], e["n_control"], e["n_treated"] = j["stratum"], len(j["ctrl"]), len(j["treat"])
            e[HEADER + ["stratum", "n_control", "n_treated"]].to_csv(o, sep="\t", index=False, header=False)
    json.dump({"mode": a.mode, "contrasts": {c: dict(status=log[c], stratum=meta[c]["stratum"],
                                                     control=meta[c]["ctrl"], treated=meta[c]["treat"])
                                             for c in log}},
              open(os.path.splitext(a.out)[0] + "_log.json", "w"), indent=1)
    print(json.dumps(log, indent=0))


if __name__ == "__main__":
    main()
