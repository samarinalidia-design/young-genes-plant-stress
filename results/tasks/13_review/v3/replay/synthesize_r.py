#!/usr/bin/env python3
"""10_synthesis: run frozen secondary code (no new fitting choices), build registered tests, scope, claims."""
import hashlib, json, math, os, subprocess, sys
import numpy as np, pandas as pd
from scipy import stats

FR = "/inputs/frozen_inputs"; REL = "/inputs/release"; OUT = "/work/replay/analysis"
os.makedirs(OUT, exist_ok=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def fin(x):
    return x is not None and isinstance(x, (int, float)) and math.isfinite(x)


contract = json.load(open(f"{FR}/contract.json"))
prim = json.load(open(f"{REL}/primary_result.json"))
rec = json.load(open(f"{REL}/receipt.json"))
rep = json.load(open(f"{REL}/independent_replay.json"))

# 1. frozen secondary code, unchanged
sec_dir = f"{OUT}/secondary"
r = subprocess.run([sys.executable, f"{FR}/prespecified_secondary.py", "--features", f"{FR}/features.tsv",
                    "--effects", f"{FR}/effects.tsv", "--contract", f"{FR}/contract.json", "--out-dir", sec_dir],
                   capture_output=True, text=True)
sys.stderr.write(r.stderr[-1500:])
if r.returncode != 0:
    sys.exit("secondary failed")
S = json.load(open(f"{sec_dir}/secondary_results.json"))

# 2. stress strata with the frozen helpers (same estimator, subset of contrasts)
sys.path.insert(0, FR); sys.path.insert(0, "/reference")
import prespecified_secondary as P  # noqa
blocks = P.load_blocks(f"{FR}/features.tsv", f"{FR}/effects.tsv")
strata = {}
for st in ("salt", "drought_or_osmotic", "cold", "heat"):
    sub = [b for b in blocks if str(b.contrast_id.iloc[0]).endswith("_" + st)]
    if not sub:
        strata[st] = {"status": "no_contrasts"}; continue
    res, est = P.run_variant(sub, contract)
    res["n_blocks"] = len(sub)
    strata[st] = res

# 3. registered tests table
rows = []


def add(tid, group, desc, res, status, note=""):
    est = res.get("estimate"); lo = res.get("ci_low"); hi = res.get("ci_high"); G = res.get("n_families")
    p = None
    if fin(est) and fin(lo) and fin(hi) and G and G >= 2 and hi > lo:
        q = stats.t.ppf(0.975, G - 1); se = (hi - lo) / (2 * q)
        p = float(2 * stats.t.sf(abs(est / se), G - 1)) if se > 0 else None
    rows.append(dict(test_id=tid, group=group, description=desc, estimate=est if fin(est) else None,
                     ci_low=lo if fin(lo) else None, ci_high=hi if fin(hi) else None, n_families=G,
                     status=res.get("status"), decision=res.get("decision"), p_raw=p, analysis_status=status, note=note))


add("primary", "primary", "standardized young-vs-ancient induction RD (release/primary_result.json)",
    dict(estimate=prim["estimate"], ci_low=prim["ci_low"], ci_high=prim["ci_high"], n_families=prim["n_taxonomic_families"],
         status=prim["status"], decision=prim["decision"]["category"]), "confirmatory",
    "only confirmatory reading = decision category; not multiplicity-adjusted (single endpoint)")
for vid, v in S["variants"].items():
    add(vid, "secondary_variant", v.get("description", ""), v, "exploratory", "single named intervention; descriptive")
for f, v in S["S10_leave_one_family_out"].items():
    add("S10_drop_" + f, "leave_one_family_out", "leave out family " + f, v, "exploratory")
for k, v in S["age_error_injection"].items():
    if isinstance(v, dict):
        add("age_error_" + k, "age_error", "fraction %s of young replaced by ancient genes" % k, v, "exploratory")
add("continuous_effect", "secondary_endpoint", S["continuous_effect"].get("definition", ""), S["continuous_effect"], "exploratory")
add("suppression_endpoint", "secondary_endpoint", S["suppression_endpoint"].get("definition", ""), S["suppression_endpoint"], "exploratory")
add("unmatched_rd", "secondary_endpoint", "naive unmatched RD (confounded by expression; descriptive)", S["unmatched_rd"], "descriptive")
add("species_weighted", "weighting", "species-weighted mean (bootstrap in primary_result is descriptive)",
    dict(estimate=S["primary_reproduced"].get("estimate_species_weighted"), status="point_only"), "descriptive")
for st, v in strata.items():
    add("stress_" + st, "stress_stratum", "stress stratum " + st, v, "exploratory",
        "registered stratum; families=%s; interval only if >= minimum families" % v.get("n_families"))
for rho, pg in S["phylogenetic"]["pgls"].items():
    for m in ("ml_lambda", "brownian_lambda1", "star_lambda0", "measurement_error_ml"):
        if isinstance(pg, dict) and m in pg:
            d = dict(pg[m]); d["n_families"] = pg.get("n_species"); d["status"] = "estimated"
            add(f"pgls_{rho}_{m}", "phylogenetic", f"PGLS on species values, {m}, {rho}; approximate node ages; df=species-1", d,
                "exploratory", "species-level, approximate tree")
if S["family_size"].get("status") != "computed":
    rows.append(dict(test_id="family_size", group="secondary_variant", description="orthogroup size-matched RD",
                     status=S["family_size"].get("status"), analysis_status="exploratory", note=S["family_size"].get("note", "")))
T = pd.DataFrame(rows)
# Holm over exploratory/secondary tests with p-values (primary excluded)
m = T.p_raw.notna() & (T.analysis_status != "confirmatory")
pv = T.loc[m, "p_raw"].to_numpy(); order = np.argsort(pv); k = len(pv); adj = np.empty(k); run = 0
for i, j in enumerate(order):
    run = max(run, min(1, (k - i) * pv[j])); adj[j] = run
T["p_holm"] = None; T.loc[m, "p_holm"] = adj
T["n_tests_in_holm_family"] = int(k)
T.to_csv(f"{OUT}/registered_tests.tsv", sep="\t", index=False, na_rep="NA", float_format="%.17g")

# 4. scope, heterogeneity, overlap
ce = pd.read_csv(f"{REL}/contrast_estimates.tsv", sep="\t")
pf = S["primary_reproduced"]["per_family"]; v = np.array(list(pf.values()))
ce_el = ce[ce.status == "eligible"].copy()
ce_el["var"] = (ce_el.young_induction_rate * (1 - ce_el.young_induction_rate) / ce_el.young_matched +
                ce_el.ancient_standardized_rate * (1 - ce_el.ancient_standardized_rate) / ce_el.ancient_matched.clip(lower=1))
fv = ce_el.groupby("taxonomic_family")["var"].apply(lambda s: s.sum() / len(s) ** 2)
w = 1 / fv.reindex(list(pf)).to_numpy(); mu = (w * v).sum() / w.sum(); Q = float((w * (v - mu) ** 2).sum()); G = len(v)
I2 = max(0.0, (Q - (G - 1)) / Q) if Q > 0 else 0.0
scope = {
    "primary": {"estimate": prim["estimate"], "ci": [prim["ci_low"], prim["ci_high"]], "decision": prim["decision"]["category"],
                "margin": prim["decision"]["margin"], "df": prim["degrees_of_freedom"],
                "reproduced_by_frozen_secondary": S["primary_reproduced"].get("estimate"),
                "independent_replay": rep, "amendments_in_receipt": rec.get("amendments")},
    "uncertainty_scope": "Interval = Student t over 9 plant-family means of measured study estimates (RNA effect estimates, matched young vs ancient genes). It is NOT biological-replicate uncertainty within studies, NOT gene-level or protein-function certainty, and not a complete phylogenetic model (PGLS sensitivity approximate; no dated tree retrievable).",
    "reading": "Interval lies inside (-0.05,+0.05): equivalent_within_margin for this estimand. Per 05b, with ~0.44x attenuation a true RD up to ~0.11 remains compatible; equivalence refers to the observed (attenuated, lineage-restricted young genes) RD, not absence of any true effect. Not evidence for or against adaptive function, de novo origin or annotation status; RNA responsiveness only.",
    "overlap": {"contrasts_total": int(len(ce)), "status_counts": ce.status.value_counts().to_dict(),
                "poor_overlap_contrasts": ce.loc[ce.status != "eligible", "contrast_id"].tolist(),
                "poor_overlap_families_excluded": sorted(set(ce.loc[ce.status != "eligible", "taxonomic_family"]) - set(ce_el.taxonomic_family)),
                "min_young_coverage_eligible": float(ce_el.young_coverage.min()), "max_smd_eligible": float(ce_el.max_smd.max()),
                "receipt_structure": rec.get("structure")},
    "lineage_heterogeneity": {"per_family": pf, "sd": float(v.std(ddof=1)), "min": float(v.min()), "max": float(v.max()),
                              "n_positive": int((v > 0).sum()), "n_negative": int((v < 0).sum()),
                              "Q_approx_binomial_within": Q, "I2_approx": I2,
                              "note": "Q/I2 use binomial sampling variance of matched rates, contrasts treated independent: approximate. Populus_trichocarpa contributes 12 of 22 contrasts but one family weight."},
    "strata": {k2: {kk: vv for kk, vv in s.items() if kk in ("status", "estimate", "n_families", "n_blocks", "per_family")} for k2, s in strata.items()},
    "power_plug_in": S.get("power"),
    "multiplicity": "Primary: single registered endpoint, unadjusted. All other rows exploratory/descriptive; Holm over rows with a t-interval p-value (n=%d), p derived from the family-level interval; no registered alternative rule was found in 05b, so Holm is declared here a priori in this task. Strata with < minimum families have no interval and no p." % k,
    "nulls_and_limits": ["Discovery quantification and validation quantification used different consumer revisions (log1p Pearson 0.946 on one run).",
                         "Validation RNA gives responsiveness only; adaptive function needs separate H4 evidence.",
                         "New archive evidence, if any, is exploratory."],
    "no_adaptation_claim": True,
}
json.dump(scope, open(f"{OUT}/precision_and_scope.json", "w"), indent=1, default=float)

# 5. sensitivity manifest
man = {"seed": contract["seed"], "contract_sha256": sha(f"{FR}/contract.json"),
       "frozen_code_sha256": {f: sha(f"{FR}/{f}") for f in ("prespecified_secondary.py", "age_tree.py", "independent_primary.py", "derive_effects.py")},
       "effects_sha256": sha(f"{FR}/effects.tsv"), "features_sha256": sha(f"{FR}/features.tsv"),
       "secondary_results": "analysis/secondary/secondary_results.json", "secondary_sha256": sha(f"{sec_dir}/secondary_results.json"),
       "tree_source": S["phylogenetic"]["tree_source"],
       "registered_variants": [t for t in T.test_id], "not_run": [k2 for k2, v2 in S["variants"].items() if v2.get("status") == "not_run"],
       "stress_strata_run_with": "frozen helpers load_blocks/run_variant, unchanged contract",
       "new_archive_evidence": "none requested; any would be exploratory"}
json.dump(man, open(f"{OUT}/sensitivity_manifest.json", "w"), indent=1)

# 6. claims
cl = []
pr = f"{REL}/primary_result.json"


def jclaim(cid, key, val, lim, sel=None):
    cl.append({"claim_id": cid, "source_path": "release/primary_result.json", "source_sha256": sha(pr),
               "selector": sel or [key], "estimate": val, "analysis_status": "confirmatory", "limitations": lim})


jclaim("C1_primary_estimate", "estimate", prim["estimate"], "Conditional on matched expression; RNA responsiveness only; variation across 9 plant families of measured study estimates")
jclaim("C2_primary_ci_low", "ci_low", prim["ci_low"], "Student t interval on family means (df 8); not replicate or protein-function uncertainty")
jclaim("C3_primary_ci_high", "ci_high", prim["ci_high"], "Student t interval on family means (df 8); decision category equivalent_within_margin (margin 0.05)")
jclaim("C4_n_families", "n_taxonomic_families", prim["n_taxonomic_families"], "Malus_domestica (Rosaceae) contrasts poor_overlap and excluded")
cl.append({"claim_id": "C5_independent_replay_difference", "source_path": "release/independent_replay.json", "source_sha256": sha(f"{REL}/independent_replay.json"),
           "selector": ["absolute_difference"], "estimate": rep["absolute_difference"], "analysis_status": "confirmatory", "limitations": "Replay of the same estimand by independent code; not independent data"})
tsv = f"{OUT}/registered_tests.tsv"
for tid, cid, lim in (("species_weighted", "C6_species_weighted", "Descriptive; weighting variant"),
                      ("unmatched_rd", "C7_unmatched_rd", "Descriptive; confounded by expression, not the estimand"),
                      ("stress_salt", "C8_salt_stratum", "Exploratory stratum"), ("stress_cold", "C9_cold_stratum", "Exploratory stratum; one or few families"),
                      ("stress_drought_or_osmotic", "C10_drought_stratum", "Exploratory stratum"),
                      ("stress_heat", "C11_heat_stratum", "Exploratory stratum; Populus only")):
    row = T[T.test_id == tid]
    if len(row) and fin(row.estimate.iloc[0]):
        cl.append({"claim_id": cid, "source_path": "analysis/registered_tests.tsv", "source_sha256": sha(tsv), "row_selector": {"test_id": tid},
                   "field": "estimate", "estimate": float(row.estimate.iloc[0]), "rounding_tolerance": 1e-8,
                   "analysis_status": "descriptive" if tid in ("species_weighted", "unmatched_rd") else "exploratory", "limitations": lim})
json.dump(cl, open(f"{OUT}/claims.json", "w"), indent=1)
print("done", len(T), "tests;", len(cl), "claims; primary reproduced", S["primary_reproduced"].get("estimate"), file=sys.stderr)
