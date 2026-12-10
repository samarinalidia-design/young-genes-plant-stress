#!/usr/bin/env python3
"""Primary design: (1) paired difference between shifts with independent and own control expression;
(2) matching on control expression per kb of CDS (normalized counts / CDS length in kb) instead of counts.
Usage (repository root): python results/eligibility_controls/per_kb_and_independent.py"""
import importlib.util, json
import pandas as pd

spec = importlib.util.spec_from_file_location("md", "results/matching_diagnostics/matching_diagnostics.py")
md = importlib.util.module_from_spec(spec); spec.loader.exec_module(md)
O = "results/eligibility_controls/results"
C = json.load(open("results/protocol/frozen_inputs/contract.json"))
ib = json.load(open(f"{O}/diagnostics/r3_independent_baseline_no_transgenic.json"))
sh = {k: {f: ib[k]["matched"]["families"][f] - ib[k]["unmatched"]["families"][f] for f in ib[k]["matched"]["families"]}
      for k in ib}
fams = sorted(sh["same_control"])
res = {"independent_minus_own": md.t_interval([sh["independent_control"][f] - sh["same_control"][f] for f in fams]),
       "families": fams}
PRIMARY = set(pd.read_csv(f"{O}/diagnostics/r3_contrasts_no_transgenic.tsv", sep="\t").contrast)
feat = pd.read_csv("results/protocol/frozen_inputs/features.tsv.gz", sep="\t",
                   usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability", "include_primary"],
                   dtype={"gene_id": str})
feat = feat[(feat.include_primary == 1) & feat.age_class.isin(["young", "ancient"])]
e = pd.read_csv("results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz", sep="\t", dtype={"gene_id": str},
                usecols=["species", "gene_id", "contrast_id", "experiment_cluster", "taxonomic_family", "control_mean",
                         "log2fc", "padj", "eligible"], na_values=["NA"])
rows = {"counts_control_only": [], "perkb_control_only": [], "perkb_all_four": []}
for cid, g in e[e.contrast_id.isin(PRIMARY) & (e.eligible == 1)].groupby("contrast_id"):
    g = g.merge(feat, on=["species", "gene_id"]); g["is_young"] = g.age_class == "young"
    meta = dict(species=g.species.iloc[0], contrast=cid, cluster=g.experiment_cluster.iloc[0],
                family=g.taxonomic_family.iloc[0])
    k = g.assign(control_mean=g.control_mean / (g.cds_length / 1000.0))
    for name, (gg, cv) in {"counts_control_only": (g, ("control",)), "perkb_control_only": (k, ("control",)),
                           "perkb_all_four": (k, md.COVS)}.items():
        rows[name].append(dict(meta, **md.analyse(gg, C, cv)))
for name, rr in rows.items():
    m, u = md.summarize(rr, "rd_matched"), md.summarize(rr, "rd_unmatched")
    res[name] = dict(matched=m, shift=md.t_interval([m["families"][f] - u["families"][f] for f in m["families"]]))
json.dump(res, open(f"{O}/extras/per_kb_and_independent.json", "w"), indent=1, default=float)
P = lambda s: (round(100 * s["estimate"], 2), round(100 * s["ci_low"], 2), round(100 * s["ci_high"], 2))
print("indep-own", fams, P(res["independent_minus_own"]))
for n in rows: print(n, "matched", P(res[n]["matched"]), "shift", P(res[n]["shift"]))
