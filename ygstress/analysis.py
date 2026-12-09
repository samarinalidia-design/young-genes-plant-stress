"""Reference estimands. Gene-age associations are not causal effects of gene birth.

The one-shot confirmatory analysis is this module and nothing else. Agents choose the
registered numbers in the contract; they cannot replace the estimator.
"""
from __future__ import annotations
import csv
import itertools
import math
import numpy as np
import pandas as pd
from scipy import stats
from .common import save_tsv, write_json


FEATURES = {"species", "gene_id", "age_class", "orthogroup", "cds_length", "gc",
            "mappability", "include_primary"}
EFFECTS = {"species", "gene_id", "contrast_id", "study_id", "experiment_cluster",
           "taxonomic_family", "stress", "control_mean", "log2fc", "lfc_se", "padj", "eligible"}
AGE_CLASSES = {"young", "ancient", "intermediate", "unresolved"}
MATCHING_KEYS = ("control", "length", "gc", "mappability")
ENDPOINT = "Standardized excess observed stress induction among supported young genes"


# --------------------------------------------------------------------------- contract

def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def validate_contract(contract, *, production=True):
    """Every field the estimator or the freeze reads, checked before anything is locked.

    A contract that passes here cannot raise KeyError inside the one-shot analysis.
    """
    problems = []

    def need(key, test, message):
        if key not in contract:
            problems.append(key + ": missing")
        elif not test(contract[key]):
            problems.append(key + ": " + message)

    need("features", lambda v: isinstance(v, str) and v, "must name the feature table")
    need("effects", lambda v: isinstance(v, str) and v, "must name the effect table")
    need("files", lambda v: isinstance(v, list) and all(isinstance(x, str) for x in v), "must be a list of file names")
    need("young_definition", lambda v: bool(v), "must describe the registered young class")
    need("age_reference_panel", lambda v: bool(v), "must list the pinned reference genomes")
    need("expected_contrasts", lambda v: isinstance(v, list), "must be a list")
    need("induction_log2fc", _number, "must be a finite number")
    need("fdr", lambda v: _number(v) and 0 < v < 1, "must lie in (0, 1)")
    need("continuous_effect_clip", lambda v: _number(v) and v > 0, "must be a positive number")
    need("minimum_matched_young", lambda v: isinstance(v, int) and not isinstance(v, bool) and v >= 1,
         "must be a positive integer")
    need("minimum_young_coverage", lambda v: _number(v) and 0 < v <= 1, "must lie in (0, 1]")
    need("maximum_smd", lambda v: _number(v) and v > 0, "must be a positive number")
    need("minimum_taxonomic_families", lambda v: isinstance(v, int) and not isinstance(v, bool) and v >= 2,
         "must be an integer of at least 2")
    floor = 1000 if production else 1
    need("bootstrap_replicates", lambda v: isinstance(v, int) and not isinstance(v, bool) and v >= floor,
         "must be an integer of at least %d" % floor)
    need("alpha", lambda v: _number(v) and 0 < v < 1, "must lie in (0, 1)")
    need("seed", lambda v: isinstance(v, int) and not isinstance(v, bool), "must be an integer")
    if production or contract.get("minimum_relevant_risk_difference") is not None:
        need("minimum_relevant_risk_difference", lambda v: _number(v) and 0 < v < 1,
             "must be a justified positive margin below one")
    cuts = contract.get("matching_cuts")
    if not isinstance(cuts, dict):
        problems.append("matching_cuts: missing")
    else:
        for key in MATCHING_KEYS:
            values = cuts.get(key)
            if (not isinstance(values, list) or len(values) < 2 or not all(_number(v) for v in values)
                    or any(b <= a for a, b in zip(values, values[1:]))):
                problems.append("matching_cuts." + key + ": needs at least two strictly increasing finite cut points")
    if "REPLACE" in str(contract.get("young_definition")) + str(contract.get("age_reference_panel")):
        problems.append("young_definition/age_reference_panel: replace the illustrative text")
    expected = contract.get("expected_contrasts")
    if isinstance(expected, list):
        pairs = []
        for item in expected:
            if not isinstance(item, dict) or not item.get("species") or not item.get("contrast_id"):
                problems.append("expected_contrasts: every entry needs species and contrast_id")
                break
            pairs.append((str(item["species"]), str(item["contrast_id"])))
        if len(set(pairs)) != len(pairs):
            problems.append("expected_contrasts: duplicate species/contrast pairs")
        if production and not expected:
            problems.append("expected_contrasts: list every expected validation species/contrast")
    if problems:
        raise ValueError("Contract defects: " + "; ".join(problems))
    return True


# --------------------------------------------------------------------------- tables

def validate_features(features):
    if not FEATURES.issubset(features.columns):
        raise ValueError("Feature table lacks columns: " + ", ".join(sorted(FEATURES - set(features.columns))))
    if features.empty:
        raise ValueError("Feature table is empty")
    if features[["species", "gene_id"]].isna().any().any() or (features.species.astype(str) == "").any() \
            or (features.gene_id.astype(str) == "").any():
        raise ValueError("Species and gene identifiers must be present for every row")
    if features.duplicated(["species", "gene_id"]).any():
        raise ValueError("Duplicate gene-universe identifier")
    if not set(features.age_class).issubset(AGE_CLASSES):
        raise ValueError("Age categories must be explicit; unknown annotation is not young age")
    if not set(pd.to_numeric(features.include_primary, errors="coerce")).issubset({0, 1}):
        raise ValueError("include_primary flags must be zero or one")
    primary = features.loc[pd.to_numeric(features.include_primary) == 1]
    for key in ("cds_length", "gc", "mappability"):
        if not np.isfinite(pd.to_numeric(primary[key], errors="coerce")).all():
            raise ValueError("Primary genes require finite matching features")
    if (pd.to_numeric(primary.cds_length) <= 0).any():
        raise ValueError("Primary CDS lengths must be positive")
    if not pd.to_numeric(primary.gc).between(0, 1).all() or not pd.to_numeric(primary.mappability).between(0, 1).all():
        raise ValueError("GC and mappability must be proportions")


def validate_effect_block(genome, group):
    """One complete species/contrast block against that species' gene universe."""
    expected = set(genome.gene_id)
    if group.duplicated(["gene_id"]).any():
        raise ValueError("Duplicate effect row")
    if not expected or set(group.gene_id) != expected:
        raise ValueError("Every contrast must include all genomic genes, including eligible=0; DEG-only inputs fail")
    for key in ("study_id", "experiment_cluster", "stress", "taxonomic_family"):
        if group[key].nunique() != 1 or str(group[key].iloc[0]) in ("", "nan", "NA"):
            raise ValueError("Inconsistent experiment metadata: " + key)
    if not set(pd.to_numeric(group["eligible"], errors="coerce")).issubset({0, 1}):
        raise ValueError("Eligibility flags must be zero or one")
    eligible = group.loc[pd.to_numeric(group.eligible) == 1]
    for key in ("log2fc", "lfc_se", "padj", "control_mean"):
        if not np.isfinite(pd.to_numeric(eligible[key], errors="coerce")).all():
            raise ValueError("Eligible outcomes require finite effects and uncertainty")
    if (pd.to_numeric(eligible.lfc_se) < 0).any() or (pd.to_numeric(eligible.control_mean) < 0).any():
        raise ValueError("Negative measurement precision or expression")
    if not pd.to_numeric(eligible.padj).between(0, 1).all():
        raise ValueError("Invalid adjusted probability")


def validate_tables(features, effects):
    if not FEATURES.issubset(features.columns) or not EFFECTS.issubset(effects.columns):
        raise ValueError("Full gene-universe or experimental-effect schema is incomplete")
    validate_features(features)
    if effects.duplicated(["species", "contrast_id", "gene_id"]).any():
        raise ValueError("Duplicate effect row")
    if not set(effects.species).issubset(set(features.species)):
        raise ValueError("Effects contain unknown species")
    for (species, _), group in effects.groupby(["species", "contrast_id"], sort=True):
        validate_effect_block(features.loc[features.species == species], group)


# --------------------------------------------------------------------------- estimator

def _weighted_mean_var(values, weights):
    values, weights = np.asarray(values, float), np.asarray(weights, float)
    mean = float(np.average(values, weights=weights))
    variance = float(np.average((values - mean) ** 2, weights=weights))
    return mean, variance


def contrast_estimate(data, contract):
    data = data.copy()
    covariates = {
        "control": np.log10(1 + pd.to_numeric(data.control_mean)),
        "length": np.log10(pd.to_numeric(data.cds_length)),
        "gc": pd.to_numeric(data.gc),
        "mappability": pd.to_numeric(data.mappability)
    }
    outside = 0
    for key, values in covariates.items():
        if not np.isfinite(values).all():
            raise ValueError("Invalid matching covariate: " + key)
        cuts = np.asarray(contract["matching_cuts"][key], dtype=float)
        if len(cuts) < 2 or not np.all(np.isfinite(cuts)) or not np.all(np.diff(cuts) > 0):
            raise ValueError("Matching cuts must be strictly increasing")
        # The outermost intervals are open-ended: a gene beyond the registered range joins
        # the nearest outer bin and is counted, instead of aborting the one-shot analysis.
        outside += int(((values < cuts[0]) | (values > cuts[-1])).sum())
        data["bin_" + key] = np.clip(np.searchsorted(cuts, values, side="right") - 1, 0, len(cuts) - 2)
    data["induced"] = (pd.to_numeric(data.log2fc) >= contract["induction_log2fc"]) & (
        pd.to_numeric(data.padj) <= contract["fdr"])
    data["bounded_log2fc"] = pd.to_numeric(data.log2fc).clip(
        -contract["continuous_effect_clip"], contract["continuous_effect_clip"])
    young_total = int((data.age_class == "young").sum())
    young_n = ancient_n = 0
    y_induced = a_induced = y_cont = a_cont = 0.0
    matched_parts = []
    bins = ["bin_" + key for key in covariates]
    for _, group in data.groupby(bins, sort=True):
        young = group.loc[group.age_class == "young"].copy()
        ancient = group.loc[group.age_class == "ancient"].copy()
        if young.empty or ancient.empty:
            continue
        ny, na = len(young), len(ancient)
        young_n += ny
        ancient_n += na
        y_induced += float(young.induced.sum())
        a_induced += ny * float(ancient.induced.mean())
        y_cont += float(young.bounded_log2fc.sum())
        a_cont += ny * float(ancient.bounded_log2fc.mean())
        young["match_weight"] = 1.0
        ancient["match_weight"] = ny / na
        matched_parts.extend([young, ancient])
    metadata = {key: str(data[key].iloc[0]) for key in
                ("species", "study_id", "experiment_cluster", "contrast_id", "stress", "taxonomic_family")}
    if young_n == 0:
        return {**metadata, "status": "no_overlap", "young_total": young_total,
                "young_matched": 0, "ancient_matched": 0, "outside_outer_cuts": outside}
    matched = pd.concat(matched_parts)
    smds = []
    for key in covariates:
        if key == "control":
            values = np.log10(1 + pd.to_numeric(matched.control_mean))
        elif key == "length":
            values = np.log10(pd.to_numeric(matched.cds_length))
        else:
            values = pd.to_numeric(matched[key])
        y = matched.age_class == "young"
        ym, yv = _weighted_mean_var(values[y], matched.loc[y, "match_weight"])
        am, av = _weighted_mean_var(values[~y], matched.loc[~y, "match_weight"])
        scale = math.sqrt((yv + av) / 2)
        smds.append(abs(ym - am) / scale if scale else (0.0 if ym == am else float("inf")))
    coverage = young_n / young_total
    max_smd = max(smds)
    passed = (young_n >= contract["minimum_matched_young"] and
              coverage >= contract["minimum_young_coverage"] and
              max_smd <= contract["maximum_smd"])
    return {
        **metadata, "status": "eligible" if passed else "poor_overlap",
        "young_total": young_total, "young_matched": young_n,
        "ancient_matched": ancient_n, "young_coverage": coverage,
        "max_smd": max_smd if math.isfinite(max_smd) else None,
        "young_induction_rate": y_induced / young_n,
        "ancient_standardized_rate": a_induced / young_n,
        "induction_risk_difference": (y_induced - a_induced) / young_n,
        "bounded_log2fc_difference": (y_cont - a_cont) / young_n,
        "outside_outer_cuts": outside
    }


def decision_from_interval(estimate, ci_low, ci_high, margin):
    """Registered reading of the primary interval. No other interpretation is confirmatory."""
    rule = ("Interval entirely inside (-margin, +margin): no practically relevant difference. "
            "Lower bound >= +margin: relevant young excess. Upper bound <= -margin: relevant young deficit. "
            "Interval excludes zero but not the margin: direction shown, relevance unresolved. "
            "Otherwise inconclusive; p > alpha alone never shows absence of an effect.")
    if estimate is None or ci_low is None or ci_high is None:
        return {"category": "not_estimable", "margin": margin, "rule": rule}
    if margin is None:
        category = "margin_not_registered"
    elif ci_low > -margin and ci_high < margin:
        category = "equivalent_within_margin" if ci_low <= 0 <= ci_high else "nonzero_but_within_margin"
    elif ci_low >= margin:
        category = "positive_and_relevant"
    elif ci_high <= -margin:
        category = "negative_and_relevant"
    elif ci_low > 0:
        category = "positive_relevance_unresolved"
    elif ci_high < 0:
        category = "negative_relevance_unresolved"
    else:
        category = "inconclusive"
    return {"category": category, "margin": margin, "rule": rule}


def meta_summary(contrasts, contract):
    available = pd.DataFrame([x for x in contrasts if x["status"] == "eligible"])
    if available.empty:
        return {"status": "INSUFFICIENT_OVERLAP", "n_contrasts": 0,
                "decision": decision_from_interval(None, None, None, contract.get("minimum_relevant_risk_difference"))}
    field = "induction_risk_difference"
    # Dependent contrasts collapse within experiment clusters, clusters within species,
    # species within taxonomic families. The family is the unit of inference.
    per_study = available.groupby(["taxonomic_family", "species", "experiment_cluster"], as_index=False)[field].mean()
    per_species = per_study.groupby(["taxonomic_family", "species"], as_index=False)[field].mean()
    per_family = per_species.groupby("taxonomic_family", as_index=False)[field].mean()
    families = sorted(per_family.taxonomic_family.unique())
    family_values = per_family.set_index("taxonomic_family").loc[families, field].to_numpy(dtype=float)
    estimate = float(family_values.mean())
    margin = contract.get("minimum_relevant_risk_difference")
    result = {
        "status": "estimated", "estimate": estimate, "units": "probability difference",
        "estimate_species_weighted": float(per_species[field].mean()),
        "n_contrasts": len(available), "n_experiment_clusters": len(per_study),
        "n_species": len(per_species), "n_taxonomic_families": len(families),
        "summary_weighting": "Equal weight per taxonomic family; species averaged within family",
        "interval_method": "Student t interval on family-level means (cluster-level approach, Ibragimov and Mueller 2010)",
        "ci_scope": "Variation across taxonomic families of measured study estimates; conditional on RNA effect estimates",
        "phylogeny_caveat": "Family clustering is not a complete phylogenetic model; prespecified PGLS sensitivity is required"
    }
    if len(families) < max(2, contract["minimum_taxonomic_families"]):
        result["status"] = "INSUFFICIENT_LINEAGES"
        result["ci_low"] = result["ci_high"] = None
        result["decision"] = decision_from_interval(None, None, None, margin)
        return result
    count = len(families)
    standard_error = float(family_values.std(ddof=1) / math.sqrt(count))
    quantile = float(stats.t.ppf(1 - contract["alpha"] / 2, count - 1))
    result.update(standard_error=standard_error, degrees_of_freedom=count - 1,
                  ci_low=estimate - quantile * standard_error,
                  ci_high=estimate + quantile * standard_error)
    # Secondary, for continuity with version 1.0 only: the percentile family bootstrap of the
    # species-weighted mean undercovers with few families and is never the confirmatory interval.
    rng = np.random.default_rng(contract["seed"])
    values = {f: per_species.loc[per_species.taxonomic_family == f, field].to_numpy() for f in families}
    boot = []
    for _ in range(contract["bootstrap_replicates"]):
        chosen = rng.choice(families, size=len(families), replace=True)
        boot.append(float(np.concatenate([values[f] for f in chosen]).mean()))
    result["secondary_species_weighted_bootstrap"] = {
        "ci_low": float(np.quantile(boot, contract["alpha"] / 2)),
        "ci_high": float(np.quantile(boot, 1 - contract["alpha"] / 2)),
        "note": "Descriptive only; anti-conservative with few families"
    }
    result["decision"] = decision_from_interval(estimate, result["ci_low"], result["ci_high"], margin)
    # No manuscript-readiness or adaptation claim is inferred from this statistical result.
    return result


def _primary_rows(joined):
    return joined.loc[(pd.to_numeric(joined.eligible) == 1) &
                      (pd.to_numeric(joined.include_primary) == 1) &
                      joined.age_class.isin(["young", "ancient"])]


def run_reference(features, effects, contract, out):
    validate_tables(features, effects)
    joined = _primary_rows(effects.merge(features, on=["species", "gene_id"], validate="many_to_one"))
    estimates = [contrast_estimate(group, contract)
                 for _, group in joined.groupby(["species", "contrast_id"], sort=True)]
    result = meta_summary(estimates, contract)
    result["data_kind"] = contract["data_kind"]
    result["endpoint"] = ENDPOINT
    save_tsv(out / "contrast_estimates.tsv", estimates)
    write_json(out / "primary_result.json", result)
    return result


def read_features(feature_path):
    # Everything is read as text: an identifier spelled "NA" stays an identifier, and numeric
    # columns are converted explicitly where they are used.
    features = pd.read_csv(feature_path, sep="\t", dtype=str, keep_default_na=False)
    validate_features(features)
    return features


def iter_effect_blocks(features, effect_path):
    """Yield (species, contrast_id), genome features and one validated, complete effect block."""
    by_species = {name: frame for name, frame in features.groupby("species", sort=True)}
    seen = set()
    with open(effect_path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not EFFECTS.issubset(set(reader.fieldnames or [])):
            raise ValueError("Incomplete effect schema; missing columns: " +
                             ", ".join(sorted(EFFECTS - set(reader.fieldnames or []))))
        for key, group in itertools.groupby(reader, key=lambda row: (row["species"], row["contrast_id"])):
            if key in seen:
                raise ValueError("Effect rows must be sorted into contiguous species/contrast blocks")
            seen.add(key)
            if key[0] not in by_species:
                raise ValueError("Unknown species in effects: " + str(key[0]))
            observed = pd.DataFrame(list(group))
            genome = by_species[key[0]]
            try:
                validate_effect_block(genome, observed)
            except ValueError as exc:
                raise ValueError("%s (species %s, contrast %s)" % (exc, key[0], key[1])) from None
            yield key, genome, observed


def _expected_pairs(contract):
    return {(str(x["species"]), str(x["contrast_id"])) for x in contract.get("expected_contrasts", [])}


def validate_effects_stream(feature_path, effect_path, contract=None, *, require_expected=True):
    """Structure only: completeness, finiteness and the registered manifest.

    Nothing here looks at how induction relates to gene age, so it may run before the
    one-shot reservation and its failure is a technical defect, not a result.
    """
    features = read_features(feature_path)
    blocks = rows = eligible = 0
    species, seen = set(), set()
    for key, _, observed in iter_effect_blocks(features, effect_path):
        blocks += 1
        rows += len(observed)
        eligible += int((pd.to_numeric(observed.eligible) == 1).sum())
        species.add(key[0])
        seen.add(key)
    if blocks == 0:
        raise ValueError("Effect table holds no contrast")
    if contract is not None and require_expected:
        expected = _expected_pairs(contract)
        if expected and seen != expected:
            missing, extra = sorted(expected - seen), sorted(seen - expected)
            raise ValueError("Observed contrasts differ from the frozen complete validation manifest; missing %s, "
                             "unexpected %s" % (missing[:5], extra[:5]))
    return {"status": "ok", "contrast_blocks": blocks, "rows": rows, "eligible_rows": eligible,
            "species": sorted(species)}


def run_reference_stream(feature_path, effect_path, contract, out):
    """Process one complete, contiguous gene-by-contrast block at a time."""
    features = read_features(feature_path)
    seen, estimates = set(), []
    for key, genome, observed in iter_effect_blocks(features, effect_path):
        seen.add(key)
        joined = _primary_rows(observed.merge(genome, on=["species", "gene_id"], validate="many_to_one"))
        if not joined.empty:
            estimates.append(contrast_estimate(joined, contract))
        else:
            estimates.append({"species": key[0], "contrast_id": key[1], "status": "no_eligible_genes"})
    expected = _expected_pairs(contract)
    if expected and seen != expected:
        raise ValueError("Observed contrasts differ from the frozen complete validation manifest")
    result = meta_summary(estimates, contract)
    result.update(data_kind=contract["data_kind"], endpoint=ENDPOINT)
    save_tsv(out / "contrast_estimates.tsv", estimates)
    write_json(out / "primary_result.json", result)
    return result
