#!/usr/bin/env python3
"""Registered sensitivities (S08 phylogenetic and measurement-error, S07 continuous/suppression,
05b E1-E6, analysis_choices S01-S14).  Descriptive: none of these replaces the primary estimate or its
decision category, and no variant is tested or selected on its outcome.

  prespecified_secondary.py --features F --effects E --contract C --out-dir D
        [--tree-json T] [--strict-young FILE] [--seed N]

Uses the reference contrast estimator for every variant (only the inputs/contract are changed) so a variant
differs from the primary by exactly one named intervention.  PGLS / measurement-error models are own code.
Tree: species_tree.json (divergence table) if present, else the versioned approximate node ages of
03_age (age_tree.py, copied unchanged).  Node ages are approximate; the sensitivity to the branch-length
transform (rho 0.5/1/2) and to lambda is reported instead of pretending a precise tree.
"""
import argparse
import copy
import json
import math
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, "/reference")
from ygstress import analysis as A  # noqa: E402

NUM = ["control_mean", "log2fc", "lfc_se", "padj", "cds_length", "gc", "mappability"]
B_COARSE = {"control": [0, 0.5, 1.5, 2.5, 4, 12], "length": [0, 2.3, 2.7, 3.1, 3.6, 8],
            "gc": [0, 0.35, 0.5, 0.65, 1], "mappability": [0, 0.8, 0.95, 1]}
ATTENUATION = 0.44  # simulated observed/true RD ratio from 05_bias_pilot


def node_age(s):
    m = re.search(r"(\d+(?:\.\d+)?)\s*Ma", str(s))
    return float(m.group(1)) if m else float("nan")


def load_blocks(features_path, effects_path):
    feats = A.read_features(features_path)
    blocks = []
    for (sp, cid), genome, obs in A.iter_effect_blocks(feats, effects_path):
        j = obs.merge(genome.drop(columns=[c for c in genome.columns if c in obs.columns and c not in ("species", "gene_id")]),
                      on=["species", "gene_id"], validate="many_to_one")
        j = j.loc[(pd.to_numeric(j.eligible) == 1) & (pd.to_numeric(j.include_primary) == 1) &
                  j.age_class.isin(["young", "ancient", "intermediate"])].copy()
        for c in NUM:
            j[c] = pd.to_numeric(j[c])
        j["node_ma"] = j["age_node"].map(node_age) if "age_node" in j.columns else np.nan
        blocks.append(j.reset_index(drop=True))
    return blocks


def aggregate(estimates, field, contract):
    av = pd.DataFrame([x for x in estimates if x.get("status") == "eligible"])
    if av.empty:
        return {"status": "no_eligible_contrasts", "estimate": None, "ci_low": None, "ci_high": None, "n_families": 0}
    ps = av.groupby(["taxonomic_family", "species", "experiment_cluster"], as_index=False)[field].mean()
    psp = ps.groupby(["taxonomic_family", "species"], as_index=False)[field].mean()
    pf = psp.groupby("taxonomic_family", as_index=False)[field].mean().sort_values("taxonomic_family")
    v = pf[field].to_numpy(float)
    G = len(v)
    out = {"status": "estimated", "estimate": float(v.mean()), "n_families": G, "n_species": len(psp),
           "n_contrasts": len(av), "estimate_species_weighted": float(psp[field].mean()),
           "per_family": {r.taxonomic_family: float(getattr(r, field)) for r in pf.itertuples()}}
    if G >= max(2, contract["minimum_taxonomic_families"]):
        se = float(v.std(ddof=1) / math.sqrt(G))
        q = float(stats.t.ppf(1 - contract["alpha"] / 2, G - 1))
        out.update(se=se, ci_low=out["estimate"] - q * se, ci_high=out["estimate"] + q * se)
        if field == "induction_risk_difference":
            out["decision"] = A.decision_from_interval(out["estimate"], out["ci_low"], out["ci_high"],
                                                      contract.get("minimum_relevant_risk_difference"))["category"]
    else:
        out.update(se=None, ci_low=None, ci_high=None, status="INSUFFICIENT_LINEAGES")
    return out


def run_variant(blocks, contract, transform=None, field="induction_risk_difference"):
    est = []
    for b in blocks:
        d = transform(b) if transform else b
        d = d.loc[d.age_class.isin(["young", "ancient"])]
        if d.empty or not (d.age_class == "young").any():
            continue
        est.append(A.contrast_estimate(d, contract))
    res = aggregate(est, field, contract)
    res["contrast_status"] = pd.Series([e.get("status") for e in est]).value_counts().to_dict() if est else {}
    return res, est


def with_contract(c, **kw):
    d = copy.deepcopy(c)
    d.update(kw)
    return d


# ------------------------------------------------------------------ transforms
def t_flip(b):
    d = b.copy()
    d["log2fc"] = -d["log2fc"]
    return d


def t_comparator_intermediate(b):
    d = b.copy()
    d.loc[d.age_class == "intermediate", "age_class"] = "ancient"
    return d


def t_ancient450(b):
    d = b.copy()
    d.loc[(d.age_class == "ancient") & (d.node_ma < 450), "age_class"] = "intermediate"
    return d


def t_no_short(b):
    return b.loc[~((b.age_class == "young") & (b.cds_length < 240))]


def t_min_control(thr):
    def f(b):
        return b.loc[np.log10(1 + b.control_mean) >= thr]
    return f


def t_inject(frac, seed):
    def f(b):
        d = b.copy()
        rng = np.random.default_rng(seed + sum(map(ord, b.species.iloc[0] + b.contrast_id.iloc[0])))
        ny = int((d.age_class == "young").sum())
        anc = np.flatnonzero((d.age_class == "ancient").to_numpy())
        k = min(len(anc), int(round(frac / (1 - frac) * ny)))
        pick = rng.choice(anc, size=k, replace=False)
        d.iloc[pick, d.columns.get_loc("age_class")] = "young"
        return d
    return f


def t_strict(ids):
    def f(b):
        keep = ~((b.age_class == "young") & ~b.gene_id.isin(ids.get(b.species.iloc[0], set())))
        return b.loc[keep]
    return f


def t_drop_family(fam):
    return lambda b: b


# ------------------------------------------------------------------ naive (unmatched) picture and denominators
def naive_and_denominators(blocks, contract):
    rows, est = [], []
    for b in blocks:
        d = b.loc[b.age_class.isin(["young", "ancient"])]
        ind = (d.log2fc >= contract["induction_log2fc"]) & (d.padj <= contract["fdr"])
        y, a = d.age_class == "young", d.age_class == "ancient"
        if y.sum() == 0 or a.sum() == 0:
            continue
        py, pa = float(ind[y].mean()), float(ind[a].mean())
        rows.append({"species": b.species.iloc[0], "contrast_id": b.contrast_id.iloc[0], "n_young": int(y.sum()),
                     "n_ancient": int(a.sum()), "n_induced": int(ind.sum()),
                     "P_induced_given_young": py, "P_induced_given_ancient": pa,
                     "P_young_given_induced": float(y[ind].mean()) if ind.any() else None,
                     "P_young_among_all": float(y.mean()), "naive_rd": py - pa,
                     "median_lfc_se_young": float(d.lfc_se[y].median()), "median_lfc_se_ancient": float(d.lfc_se[a].median()),
                     "median_log10_control_young": float(np.log10(1 + d.control_mean[y]).median()),
                     "median_log10_control_ancient": float(np.log10(1 + d.control_mean[a]).median())})
        est.append({"status": "eligible", "species": rows[-1]["species"], "experiment_cluster": b.experiment_cluster.iloc[0],
                    "taxonomic_family": b.taxonomic_family.iloc[0], "naive_rd": py - pa})
    return rows, aggregate(est, "naive_rd", contract)


def orthogroup_level(blocks, contract):
    out = []
    for b in blocks:
        og = b["orthogroup"].astype(str) if "orthogroup" in b.columns else None
        if og is None or (og.isin(["NA", "", "nan", "none"])).mean() > 0.95:
            return {"status": "orthogroup_unavailable", "note": "features.tsv has no informative orthogroup (03_age: cross-species orthogroups not done); family-level responsiveness cannot be computed."}
        d = b.loc[b.age_class.isin(["young", "ancient"]) & ~og.isin(["NA", "", "nan", "none"])].copy()
        d["induced"] = (d.log2fc >= contract["induction_log2fc"]) & (d.padj <= contract["fdr"])
        g = d.groupby("orthogroup").agg(size=("gene_id", "size"), resp=("induced", "max"),
                                         young=("age_class", lambda s: bool((s == "young").all())),
                                         ancient=("age_class", lambda s: bool((s == "ancient").all())))
        g = g.loc[g.young | g.ancient]
        g["bin"] = pd.cut(g["size"], [0, 1, 2, 5, 10**9], labels=["1", "2", "3-5", "6+"])
        py = g.loc[g.young].groupby("bin", observed=True).resp.agg(["mean", "size"])
        pa = g.loc[g.ancient].groupby("bin", observed=True).resp.mean()
        common = py.index.intersection(pa.index)
        if len(common) == 0 or py.loc[common, "size"].sum() == 0:
            continue
        w = py.loc[common, "size"]
        out.append({"species": b.species.iloc[0], "contrast_id": b.contrast_id.iloc[0],
                    "size_matched_family_rd": float(((py.loc[common, "mean"] - pa.loc[common]) * w).sum() / w.sum()),
                    "n_young_og": int(w.sum())})
    return {"status": "computed", "per_contrast": out}


# ------------------------------------------------------------------ phylogenetic sensitivity
def tree_table(path):
    if path and os.path.exists(path):
        d = json.load(open(path))
        return {(a, b): float(v) for a, b, v in d["pairs"]}, d.get("source", path)
    import age_tree
    return age_tree.divergence_table(), "03_age/scripts/common.py approximate node ages (age_tree.py)"


def gls(y, C, V=None):
    n = len(y)
    M = C if V is None else C + V
    Mi = np.linalg.inv(M)
    one = np.ones(n)
    s = float(one @ Mi @ one)
    mu = float(one @ Mi @ y / s)
    r = y - mu
    q = float(r @ Mi @ r)
    sign, logdet = np.linalg.slogdet(M)
    return mu, s, q, logdet


def pgls_block(per_species, D, species_var, alpha, transform_rho=1.0):
    sp = [s for s in per_species if all((s, t) in D for t in per_species if t != s)]
    miss = sorted(set(per_species) - set(sp))
    n = len(sp)
    if n < 3:
        return {"status": "too_few_species_in_tree", "n_species": n, "missing_from_tree": miss}
    y = np.array([per_species[s] for s in sp])
    Dm = np.array([[D[(a, b)] ** transform_rho if a != b else 0.0 for b in sp] for a in sp])
    H = Dm.max()
    base = H - Dm
    np.fill_diagonal(base, H)
    res = {"n_species": n, "missing_from_tree": miss, "transform_rho": transform_rho}
    q = float(stats.t.ppf(1 - alpha / 2, n - 1))
    best = None
    for lam in np.round(np.arange(0, 1.0001, 0.05), 2):
        C = base * lam
        np.fill_diagonal(C, H)
        C = C / H
        mu, s, qq, logdet = gls(y, C)
        sigma2 = qq / n
        ll = -0.5 * (n * math.log(2 * math.pi * sigma2) + logdet + n)
        if best is None or ll > best[0]:
            best = (ll, lam, mu, s, qq)
    for name, lam in (("ml_lambda", best[1]), ("brownian_lambda1", 1.0), ("star_lambda0", 0.0)):
        C = base * lam
        np.fill_diagonal(C, H)
        C = C / H
        mu, s, qq, _ = gls(y, C)
        sigma2 = qq / (n - 1)
        se = math.sqrt(sigma2 / s)
        res[name] = {"lambda": float(lam), "estimate": mu, "se": se, "ci_low": mu - q * se, "ci_high": mu + q * se,
                     "df": n - 1}
    # measurement error: V = diag(species sampling variance); tau2 * C(lambda=1) + V, ML over a tau2 grid
    v = np.array([species_var.get(s, np.nan) for s in sp])
    if np.isfinite(v).all():
        C1 = base / H
        best2 = None
        for tau2 in np.concatenate([[0.0], np.logspace(-6, -0.5, 60)]):
            M = tau2 * C1 + np.diag(v)
            Mi = np.linalg.inv(M)
            one = np.ones(n)
            s = float(one @ Mi @ one)
            mu = float(one @ Mi @ y / s)
            r = y - mu
            ll = -0.5 * (np.linalg.slogdet(M)[1] + float(r @ Mi @ r))
            if best2 is None or ll > best2[0]:
                best2 = (ll, tau2, mu, s)
        _, tau2, mu, s = best2
        se = math.sqrt(1 / s)
        res["measurement_error_ml"] = {"tau2": float(tau2), "estimate": mu, "se_model": se, "ci_low": mu - q * se,
                                       "ci_high": mu + q * se, "df": n - 1,
                                       "note": "species sampling variance from binomial variances of matched rates, contrasts treated as independent (anti-conservative where controls are shared)"}
    return res


def species_values(est):
    av = pd.DataFrame([e for e in est if e.get("status") == "eligible"])
    if av.empty:
        return {}, {}
    av["var"] = (av.young_induction_rate * (1 - av.young_induction_rate) / av.young_matched +
                 av.ancient_standardized_rate * (1 - av.ancient_standardized_rate) / av.ancient_matched.clip(lower=1))
    ps = av.groupby(["species", "experiment_cluster"], as_index=False).agg(rd=("induction_risk_difference", "mean"),
                                                                           v=("var", "mean"), k=("var", "size"))
    ps["v"] = ps.v / ps.k
    sp = ps.groupby("species").agg(rd=("rd", "mean"), v=("v", "sum"), k=("v", "size"))
    sp["v"] = sp.v / sp.k ** 2
    return sp.rd.to_dict(), sp.v.to_dict()


# ------------------------------------------------------------------ power
def power_table(base, contract):
    pf = np.array(list(base["per_family"].values()), float) if base.get("per_family") else np.array([])
    G = len(pf)
    if G < 2:
        return {"status": "not_available"}
    se = float(pf.std(ddof=1) / math.sqrt(G))
    q = float(stats.t.ppf(1 - contract["alpha"] / 2, G - 1))
    m = contract["minimum_relevant_risk_difference"]
    rows = []
    for true in (0.0, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15):
        mu = ATTENUATION * true
        ncp = mu / se if se > 0 else float("inf")
        p_excl0 = float(1 - stats.nct.cdf(q, G - 1, ncp) + stats.nct.cdf(-q, G - 1, ncp))
        # plug-in normal approximation for equivalence: |obs| + q*se < m
        p_equiv = float(stats.norm.cdf((m - q * se - mu) / se) - stats.norm.cdf((-m + q * se - mu) / se)) if m > q * se else 0.0
        rows.append({"true_rd": true, "expected_observed": mu, "power_exclude_zero": p_excl0, "p_equivalent_within_margin": p_equiv})
    return {"status": "plug_in", "families": G, "observed_se_of_family_mean": se, "t_quantile": q,
            "attenuation_assumed": ATTENUATION, "margin": m,
            "interval_halfwidth": q * se, "equivalence_possible": bool(m > q * se),
            "note": "plug-in from the observed between-family SD (itself uncertain with few families); not a post-hoc power claim about the observed estimate",
            "rows": rows}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--effects", required=True)
    ap.add_argument("--contract", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tree-json", default=os.path.join(HERE, "species_tree.json"))
    ap.add_argument("--strict-young", default=None, help="TSV species<TAB>gene_id of audited-strict young genes")
    ap.add_argument("--seed", type=int, default=None)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    c = json.load(open(a.contract))
    seed = c["seed"] if a.seed is None else a.seed
    blocks = load_blocks(a.features, a.effects)
    R = {"contract_seed": seed, "n_blocks": len(blocks), "variants": {}}

    base, est = run_variant(blocks, c)
    R["primary_reproduced"] = base
    V = R["variants"]

    def add(vid, desc, res):
        r = {k: res.get(k) for k in ("status", "estimate", "ci_low", "ci_high", "n_families", "n_contrasts", "decision", "estimate_species_weighted")}
        r["description"] = desc
        V[vid] = r

    # S01-S06, S13: threshold/gate variants
    for vid, kw in (("S01", {"induction_log2fc": 0.585}), ("S02", {"induction_log2fc": 2.0}), ("S03", {"fdr": 0.01}),
                    ("S04", {"maximum_smd": 0.10}), ("S05", {"maximum_smd": 0.25}),
                    ("S06", {"minimum_relevant_risk_difference": 0.03}), ("S13", {"minimum_young_coverage": 0.80}),
                    ("S07", {"matching_cuts": B_COARSE})):
        res, _ = run_variant(blocks, with_contract(c, **kw))
        add(vid, "contract change " + json.dumps(kw), res)
    # S09 species-weighted is in the primary reproduction; S10 leave-one-family-out
    fams = sorted({b.taxonomic_family.iloc[0] for b in blocks})
    loo = {}
    for f in fams:
        res, _ = run_variant([b for b in blocks if b.taxonomic_family.iloc[0] != f], c)
        loo[f] = {k: res.get(k) for k in ("status", "estimate", "ci_low", "ci_high", "n_families", "decision")}
    R["S10_leave_one_family_out"] = loo
    res, _ = run_variant(blocks, c, t_comparator_intermediate); add("S11", "ancient plus intermediate comparator", res)
    res, _ = run_variant(blocks, c, t_no_short); add("S12", "young proteins < 80 aa excluded", res)
    res, _ = run_variant(blocks, c, t_ancient450); add("E1c_ancient450", "ancient requires node >= 450 Ma", res)
    # E2 detectability
    res, _ = run_variant(blocks, c, t_min_control(1.3)); add("E2a_min_control_1.3", "log10(1+control_mean) >= 1.3", res)
    # E4 / E1 strict
    if a.strict_young and os.path.exists(a.strict_young):
        ids = {}
        for l in open(a.strict_young):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0] != "species":
                ids.setdefault(p[0], set()).add(p[1])
        res, _ = run_variant(blocks, c, t_strict(ids)); add("E1a_audited_strict_young", "young restricted to audit-strict list " + a.strict_young, res)
    else:
        V["E1a_audited_strict_young"] = {"status": "not_run", "description": "no audit-strict young list supplied (03_age audit incomplete)"}
    # age-error injection (known contamination of young by ancient-like genes)
    R["age_error_injection"] = {}
    for frac in (0.1, 0.2, 0.3):
        res, _ = run_variant(blocks, c, t_inject(frac, seed))
        R["age_error_injection"][str(frac)] = {k: res.get(k) for k in ("status", "estimate", "ci_low", "ci_high", "n_families", "decision")}
    R["age_error_injection"]["note"] = "fraction of the young set replaced by random ancient genes (seeded); expected attenuation of RD by (1-fraction) if contamination is random"
    # continuous effect and suppression
    cont = aggregate(est, "bounded_log2fc_difference", c)
    R["continuous_effect"] = {k: cont.get(k) for k in ("status", "estimate", "ci_low", "ci_high", "n_families", "per_family")}
    R["continuous_effect"]["definition"] = "standardized mean of log2fc clipped to +/-%g, young minus matched ancient" % c["continuous_effect_clip"]
    sup, _ = run_variant(blocks, c, t_flip)
    R["suppression_endpoint"] = {k: sup.get(k) for k in ("status", "estimate", "ci_low", "ci_high", "n_families", "decision")}
    R["suppression_endpoint"]["definition"] = "log2fc <= -induction_log2fc and padj <= fdr (sign flipped, same gates)"
    # unmatched picture + denominators + family size
    rows, naive = naive_and_denominators(blocks, c)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, "denominators_unmatched.tsv"), sep="\t", index=False)
    R["unmatched_rd"] = {k: naive.get(k) for k in ("status", "estimate", "ci_low", "ci_high", "n_families", "per_family")}
    R["family_size"] = orthogroup_level(blocks, c)
    # phylogenetic
    D, src = tree_table(a.tree_json)
    spv, spvar = species_values(est)
    R["phylogenetic"] = {"tree_source": src, "node_ages": "approximate; see tree note", "species_values": spv}
    R["phylogenetic"]["pgls"] = {("rho_%g" % rho): pgls_block(spv, D, spvar, c["alpha"], rho) for rho in (0.5, 1.0, 2.0)}
    # power
    R["power"] = power_table(base, c)
    json.dump(R, open(os.path.join(a.out_dir, "secondary_results.json"), "w"), indent=1, default=float)
    print("secondary done; primary reproduced estimate:", base.get("estimate"), file=sys.stderr)


if __name__ == "__main__":
    main()
