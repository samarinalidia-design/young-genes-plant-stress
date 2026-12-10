#!/usr/bin/env python3
"""Gate outcome and reason for every contrast (control-sample rule, transgenic stratum excluded), with replicate
numbers per arm. Output: results/eligibility_controls/results/extras/gate_reasons.tsv
Usage (repository root): python results/eligibility_controls/gate_reasons.py"""
import importlib.util, json
import pandas as pd
spec = importlib.util.spec_from_file_location("md", "results/matching_diagnostics/matching_diagnostics.py")
md = importlib.util.module_from_spec(spec); spec.loader.exec_module(md)
C = json.load(open("results/protocol/frozen_inputs/contract.json"))
f = pd.read_csv("results/protocol/frozen_inputs/features.tsv.gz", sep="\t", dtype={"gene_id": str},
                usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability", "include_primary"])
f = f[(f.include_primary == 1) & f.age_class.isin(["young", "ancient"])]
e = pd.read_csv("results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz", sep="\t", dtype={"gene_id": str},
                na_values=["NA"])
e = e[(e.eligible == 1) & (e.stratum != "GmACO9_OE")].merge(f, on=["species", "gene_id"])
e["is_young"] = e.age_class == "young"
d = pd.read_csv("results/per_level_contrasts/design/design_corrected.tsv", sep="\t", dtype=str)
rows = []
for cid, g in e.groupby("contrast_id"):
    r = md.analyse(g, C, md.COVS) or {}
    reasons = []
    if r.get("n_matched", 0) < C["minimum_matched_young"]: reasons.append("fewer than 50 matched young genes")
    if r and r["coverage"] < C["minimum_young_coverage"]: reasons.append("coverage < 0.75")
    if r and r["max_smd_after"] > C["maximum_smd"]: reasons.append("SMD > 0.15")
    rows.append(dict(contrast=cid, species=g.species.iloc[0], family=g.taxonomic_family.iloc[0],
                     n_young_eligible=int(g.is_young.sum()), n_matched=r.get("n_matched"),
                     coverage=r.get("coverage"), max_smd_after=r.get("max_smd_after"),
                     passes=bool(r.get("ok")), reason="; ".join(reasons)))
t = pd.DataFrame(rows)
# replicates (biological units) per arm from the strata plan
spec = importlib.util.spec_from_file_location("rs", "results/per_level_contrasts/rederive_strata.py")
rs = importlib.util.module_from_spec(spec); spec.loader.exec_module(rs)
rep = {j["cid"]: (len(j["ctrl"]), len(j["treat"])) for j in rs.plan(d, "strata")}
t["n_control"] = t.contrast.map(lambda c: rep.get(c, (None, None))[0])
t["n_treated"] = t.contrast.map(lambda c: rep.get(c, (None, None))[1])
t.to_csv("results/eligibility_controls/results/extras/gate_reasons.tsv", sep="\t", index=False)
print(t.passes.sum(), len(t)); print(t[~t.passes][["species", "n_young_eligible", "n_matched", "reason", "n_control", "n_treated"]])
print(t.groupby("species")[["n_control", "n_treated"]].agg(["min", "max"]))
