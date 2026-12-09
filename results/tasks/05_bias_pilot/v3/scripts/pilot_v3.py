"""05 pilot v3 (revision): covariate-only overlap/gates on revised 03_age features + legacy denominators.
Gates never use outcomes. Legacy denominators use outcomes descriptively and are separate."""
import sys, json, os
os.makedirs("/work/qc", exist_ok=True)
import numpy as np, pandas as pd
sys.path.insert(0, "/reference")
from ygstress.analysis import contrast_estimate

prev = json.load(open("/previous/qc/pilot_log.json"))
cuts = prev["cuts"]
feat = pd.read_csv("/inputs/03_age/features.tsv", sep="\t", dtype=str, keep_default_na=False)
feat["young_flag"] = feat.age_class
feat["age_node0"] = feat.age_node.str.split("|").str[0]
eff = pd.read_csv("/inputs/04_discovery_rna/discovery_effects.tsv", sep="\t", dtype=str, keep_default_na=False)
eff = eff[eff.eligible == "1"]
fp = feat[feat.include_primary == "1"][["species", "gene_id", "age_class", "age_node0", "gene_origin", "cds_length", "gc",
                                         "mappability", "orthogroup"]]
fe = eff.merge(fp, on=["species", "gene_id"], how="inner")
fe["orthogroup"] = np.where(fe.orthogroup.isin(["NA", ""]), fe.gene_id, fe.orthogroup)
rows = []
base = dict(induction_log2fc=1.0, fdr=0.05, continuous_effect_clip=5.0)
configs = {"min50_cov0.80_smd0.10": (50, .80, .10), "min50_cov0.75_smd0.15": (50, .75, .15),
           "min30_cov0.70_smd0.15": (30, .70, .15), "min50_cov0.60_smd0.25": (50, .60, .25),
           "min50_cov0.80_smd0.15": (50, .80, .15)}
gate_summary = []
for sc, mc in cuts.items():
    res = {}
    for cid, g in fe.groupby("contrast_id"):
        c = dict(base, matching_cuts=mc, minimum_matched_young=1, minimum_young_coverage=0.0, maximum_smd=1e9)
        r = contrast_estimate(g[g.age_class.isin(["young", "ancient"])], c)
        res[cid] = r
        for k in ("young_total", "young_matched", "ancient_matched", "young_coverage", "max_smd"):
            rows.append(("overlap", sc, cid, k, r.get(k, np.nan)))
    meta = fe.drop_duplicates("contrast_id").set_index("contrast_id").taxonomic_family
    for cn, (mm, cv, sm) in configs.items():
        ok = [cid for cid, r in res.items() if r.get("young_matched", 0) >= mm and r.get("young_coverage", 0) >= cv
              and (r.get("max_smd") if r.get("max_smd") is not None else 9) <= sm]
        fam = sorted(set(meta[ok]))
        rows.append(("gate", sc, cn, "n_contrasts_passing", len(ok)))
        rows.append(("gate", sc, cn, "n_families_passing", len(fam)))
        gate_summary.append(dict(scenario=sc, config=cn, contrasts=ok, families=fam))
# prior simulations retained (parameters from prior age classes; rerun flagged for next call)
op = pd.read_csv("/previous/overlap_power.tsv", sep="\t")
old = op[op.kind != "overlap"].copy()
old = old[~old.kind.isin(["gate"])]
old["kind"] = "prev_" + old.kind
new = pd.DataFrame(rows, columns=["kind", "scenario", "config", "metric", "value"])
pd.concat([new, old]).to_csv("/work/overlap_power.tsv", sep="\t", index=False)
json.dump(gate_summary, open("/work/qc/gate_summary.json", "w"), indent=1)

# age counts
fp.groupby(["species", "age_class"]).size().unstack(fill_value=0).to_csv("/work/qc/species_age_counts.tsv", sep="\t")
fp.groupby(["age_class", "age_node0"]).size().rename("n").reset_index().to_csv("/work/qc/age_node_counts.tsv", sep="\t", index=False)
feat.groupby(["species", "age_class", "include_primary"]).size().rename("n").reset_index().to_csv(
    "/work/qc/species_age_all.tsv", sep="\t", index=False)

# legacy denominators (outcome-descriptive, separate from gates)
leg = []
for cid, g in fe.groupby("contrast_id"):
    g = g[g.age_class.isin(["young", "ancient"])].copy()
    ind = (pd.to_numeric(g.log2fc) >= 1) & (pd.to_numeric(g.padj) <= 0.05)
    deg = (pd.to_numeric(g.padj) <= 0.05)
    y = g.age_class == "young"
    l2 = pd.to_numeric(g.log2fc).abs()
    d = dict(contrast_id=cid, species=g.species.iloc[0], family=g.taxonomic_family.iloc[0],
             n_genes=len(g), n_young=int(y.sum()), n_induced=int(ind.sum()), n_young_induced=int((ind & y).sum()),
             P_young_given_induced=(ind & y).sum() / max(ind.sum(), 1),
             P_induced_given_young=(ind & y).sum() / max(y.sum(), 1),
             P_induced_given_ancient=(ind & ~y).sum() / max((~y).sum(), 1),
             P_young_background=y.mean(),
             enrichment_young_in_induced=((ind & y).sum() / max(ind.sum(), 1)) / y.mean(),
             P_deg_given_young=(deg & y).sum() / max(y.sum(), 1), P_deg_given_ancient=(deg & ~y).sum() / max((~y).sum(), 1),
             median_absl2fc_induced_young=float(l2[ind & y].median()) if (ind & y).any() else np.nan,
             median_absl2fc_induced_ancient=float(l2[ind & ~y].median()) if (ind & ~y).any() else np.nan,
             n_young_families_gene_unit=g[y].orthogroup.nunique(), n_induced_young_families=g[ind & y].orthogroup.nunique(),
             family_unit_P_induced_given_young=g[ind & y].orthogroup.nunique() / max(g[y].orthogroup.nunique(), 1))
    leg.append(d)
pd.DataFrame(leg).to_csv("/work/qc/legacy_denominators.tsv", sep="\t", index=False)
# detection (eligibility) by age: breadth of detectability, not responsiveness
allr = pd.read_csv("/inputs/04_discovery_rna/discovery_effects.tsv", sep="\t", dtype=str, keep_default_na=False,
                   usecols=["species", "gene_id", "contrast_id", "eligible"])
allr = allr.merge(feat[feat.include_primary == "1"][["species", "gene_id", "age_class"]], on=["species", "gene_id"])
allr["eligible"] = allr.eligible.astype(int)
allr.groupby(["contrast_id", "age_class"]).eligible.agg(["mean", "size"]).reset_index().to_csv(
    "/work/qc/eligible_fraction_by_age.tsv", sep="\t", index=False)
print("done", file=sys.stderr)
