#!/usr/bin/env python3
"""Pre-specified 2 x 2 analysis and predictions H1-H5 of PLAN.md for one cohort.

analyse(effects_registered, effects_controls, outdir, contrasts=None) -> dict
  effects tables in the effects_strata format (species, gene_id, contrast_id, experiment_cluster, taxonomic_family,
  stress, control_mean, log2fc, padj, eligible); the two tables differ only in eligible/padj.
"""
import collections
import importlib.util
import json
import os

import numpy as np
import pandas as pd

ROOT = os.getcwd()


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


md = _load("md", os.path.join(ROOT, "results/matching_diagnostics/matching_diagnostics.py"))
C = json.load(open(os.path.join(ROOT, "results/protocol/frozen_inputs/contract.json")))


def _feat():
    f = pd.read_csv(os.path.join(ROOT, "results/protocol/frozen_inputs/features.tsv.gz"), sep="\t",
                    usecols=["species", "gene_id", "age_class", "cds_length", "gc", "mappability", "include_primary"],
                    dtype={"gene_id": str})
    return f[(f.include_primary == 1) & f.age_class.isin(["young", "ancient"])].drop(columns="include_primary")


def _rows(eff, feat, cset=None):
    out = []
    e = eff[(eff.eligible == 1)]
    if cset is not None:
        e = e[e.contrast_id.isin(cset)]
    for cid, g in e.groupby("contrast_id", sort=True):
        m = dict(species=g.species.iloc[0], contrast=cid, cluster=g.experiment_cluster.iloc[0],
                 family=g.taxonomic_family.iloc[0])
        g = g.merge(feat, on=["species", "gene_id"])
        g["is_young"] = g.age_class == "young"
        r = md.analyse(g, C, md.COVS)
        if r is not None:
            out.append(dict(m, **r))
    return out


def _fam(rows, key):
    return md.family_means(rows, key) if rows else {}


def _summ(vals):
    v = list(vals.values()) if isinstance(vals, dict) else list(vals)
    if len(v) >= 2:
        s = md.t_interval(v)
    else:
        s = dict(estimate=float(np.mean(v)) if v else float("nan"), ci_low=float("nan"), ci_high=float("nan"),
                 p=float("nan"), k=len(v))
    return s


def analyse(eff_reg, eff_ctl, outdir, contrasts=None):
    os.makedirs(outdir, exist_ok=True)
    feat = _feat()
    cols = ["species", "gene_id", "contrast_id", "experiment_cluster", "taxonomic_family", "control_mean", "log2fc",
            "padj", "eligible"]
    R = pd.read_csv(eff_reg, sep="\t", usecols=lambda c: c in cols + ["stratum"], dtype={"gene_id": str},
                    na_values=["NA"])
    Q = pd.read_csv(eff_ctl, sep="\t", usecols=lambda c: c in cols + ["stratum"], dtype={"gene_id": str},
                    na_values=["NA"])
    for x in (R, Q):
        if "stratum" in x:
            x.drop(x.index[x.stratum == "GmACO9_OE"], inplace=True)
    if contrasts is not None:
        R, Q = R[R.contrast_id.isin(contrasts)], Q[Q.contrast_id.isin(contrasts)]
    q_rows = _rows(Q, feat)
    cset = {r["contrast"] for r in q_rows if r["ok"]}
    q_ok = [r for r in q_rows if r["contrast"] in cset]
    r_ok = _rows(R, feat, cset)
    res = {"n_contrasts_passing_controls_rule": len(cset), "contrasts": sorted(cset)}
    cells = {}
    for rule, rows in (("registered", r_ok), ("controls", q_ok)):
        for k in ("rd_unmatched", "rd_matched"):
            cells[f"{rule}_{k}"] = _fam(rows, k)
    res["cells"] = {k: dict(_summ(v), families=v) for k, v in cells.items()}
    fams = sorted(cells["controls_rd_matched"])

    def diff(a, b):
        d = {f: cells[b][f] - cells[a][f] for f in fams}
        return dict(_summ(d), families=d, negative=int(sum(v < 0 for v in d.values())))
    res["eligibility_effect_unmatched"] = diff("registered_rd_unmatched", "controls_rd_unmatched")
    res["eligibility_effect_matched"] = diff("registered_rd_matched", "controls_rd_matched")
    res["shift_registered"] = diff("registered_rd_unmatched", "registered_rd_matched")
    res["shift_controls"] = diff("controls_rd_unmatched", "controls_rd_matched")
    inter = {f: res["shift_controls"]["families"][f] - res["shift_registered"]["families"][f] for f in fams}
    res["interaction_shift_controls_minus_registered"] = dict(_summ(inter), families=inter)
    # genes admitted only through treated reads
    m = R[R.contrast_id.isin(cset) & (R.eligible == 1)].merge(
        Q[["species", "gene_id", "contrast_id", "eligible"]].rename(columns={"eligible": "el_ctl"}),
        on=["species", "gene_id", "contrast_id"]).merge(feat[["species", "gene_id", "age_class"]],
                                                         on=["species", "gene_id"])
    m["only_treated"] = m.el_ctl == 0
    m["induced"] = (m.log2fc >= C["induction_log2fc"]) & (m.padj <= C["fdr"])
    sh = collections.defaultdict(dict)
    for (fam, age), h in m.groupby(["taxonomic_family", "age_class"]):
        sh[fam][age] = dict(share_eligible=float(h.only_treated.mean()),
                            share_induced=float((h.only_treated & h.induced).sum() / max(1, h.induced.sum())))
    res["admitted_only_by_treated"] = sh
    # predictions
    h1 = {f: v["young"]["share_eligible"] > v["ancient"]["share_eligible"] for f, v in sh.items()
          if "young" in v and "ancient" in v}
    eu, em = res["eligibility_effect_unmatched"], res["eligibility_effect_matched"]
    mab_u = float(np.mean([abs(x) for x in eu["families"].values()]))
    mab_m = float(np.mean([abs(x) for x in em["families"].values()]))
    k = len(fams)
    res["predictions"] = {
        "H1": dict(per_family=h1, supported=bool(h1) and all(h1.values())),
        "H2": dict(mean=eu["estimate"], negative=eu["negative"], k=k,
                   supported=bool(eu["estimate"] < 0 and eu["negative"] >= k - 1)),
        "H3": dict(mean_abs_matched=mab_m, mean_abs_unmatched=mab_u, supported=bool(mab_m < mab_u)),
        "H4": dict(mean_matched_controls=res["cells"]["controls_rd_matched"]["estimate"],
                   supported=bool(res["cells"]["controls_rd_matched"]["estimate"] <= 0.02)),
        "H5": dict(shift_registered=res["shift_registered"]["estimate"],
                   interaction=res["interaction_shift_controls_minus_registered"]["estimate"],
                   supported=bool(res["shift_registered"]["estimate"] < 0 and
                                  res["interaction_shift_controls_minus_registered"]["estimate"] > 0)),
    }
    res["replication_supported"] = all(res["predictions"][h]["supported"] for h in ("H1", "H2", "H4"))
    pd.DataFrame(q_rows).to_csv(os.path.join(outdir, "contrasts_controls.tsv"), sep="\t", index=False)
    pd.DataFrame(r_ok).to_csv(os.path.join(outdir, "contrasts_registered.tsv"), sep="\t", index=False)
    return res
