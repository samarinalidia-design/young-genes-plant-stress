#!/usr/bin/env python3
"""Build all main display items from real accepted tables. Run from /work.
Inputs: /inputs/10_synthesis/analysis/{registered_tests.tsv,precision_and_scope.json},
        /inputs/08_protocol/{cohort_manifest.tsv,features.tsv}
Outputs: figures/figN.{pdf,svg,png}, figures/figN_source.tsv, figures/manifest.json, figures/source_manifest.tsv
Revision (New Phytologist): variant-specific labels in Fig. 3a (S06 shows margin 0.03), distinct
colour for Rutaceae vs black stratum-mean diamond in Fig. 4a, shorter panel titles in Fig. 1c,d,
expanded legends. No number or source table changed.
Set REVIEWED=1 in the environment (or edit) only after PNGs were opened and judged.
"""
import json, hashlib, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REVIEWED = os.path.exists("figures/reviewed.flag")
OUT = "figures"
os.makedirs(OUT, exist_ok=True)
SYN = "/inputs/10_synthesis/analysis/"
PRO = "/inputs/08_protocol/"
BLUE, ORANGE, GREEN, VERM, SKY, PURP, YEL, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#CC79A7", "#F0E442", "#7f7f7f"
WINE = "#882255"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "pdf.fonttype": 42,
                     "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
MARGIN = 0.05

tests = pd.read_csv(SYN + "registered_tests.tsv", sep="\t", dtype=str, keep_default_na=False)
for c in ["estimate", "ci_low", "ci_high", "p_raw", "p_holm"]:
    tests[c] = pd.to_numeric(tests[c], errors="coerce")
tests["n_families"] = pd.to_numeric(tests["n_families"], errors="coerce")
P = json.load(open(SYN + "precision_and_scope.json"))


def save(fig, n, src):
    src.to_csv(f"{OUT}/fig{n}_source.tsv", sep="\t", index=False)
    fig.savefig(f"{OUT}/fig{n}.pdf")
    fig.savefig(f"{OUT}/fig{n}.svg")
    fig.savefig(f"{OUT}/fig{n}.png", dpi=300)
    plt.close(fig)


def forest(ax, df, labelcol="label", color=BLUE, ylabel_size=6.5, xlabel="Risk difference, young minus matched ancient"):
    df = df.reset_index(drop=True)
    y = np.arange(len(df))[::-1]
    for yi, r in zip(y, df.itertuples()):
        if np.isfinite(r.ci_low):
            ax.plot([r.ci_low, r.ci_high], [yi, yi], color=color, lw=1.2)
            ax.plot(r.estimate, yi, "o", color=color, ms=3.5)
        else:
            ax.plot(r.estimate, yi, "D", mfc="white", mec=VERM, ms=3.5)
    ax.set_yticks(y)
    ax.set_yticklabels(df[labelcol], fontsize=ylabel_size)
    ax.axvline(0, color="k", lw=0.6)
    for m in (-MARGIN, MARGIN):
        ax.axvline(m, color=GREY, lw=0.8, ls="--")
    ax.set_xlabel(xlabel)
    return y


# ---------------- Fig 1: scope ----------------
cm = pd.read_csv(PRO + "cohort_manifest.tsv", sep="\t", dtype=str, keep_default_na=False)
cm["species"] = cm["species"].str.replace("_", " ")
species_list = sorted(cm["species"].unique())
a = cm.groupby(["species", "cohort"]).size().unstack(fill_value=0)
b = cm.groupby(["stress", "cohort"]).size().unstack(fill_value=0)
ft = pd.read_csv(PRO + "features.tsv", sep="\t", dtype=str, keep_default_na=False,
                 usecols=["species", "age_class", "include_primary"])
ft["species"] = ft["species"].str.replace("_", " ")
c_all = ft.groupby(["species", "age_class"]).size().unstack(fill_value=0)
c_inc = ft[ft.include_primary == "1"].groupby(["species", "age_class"]).size().unstack(fill_value=0)
src = pd.concat([
    a.reset_index().melt(id_vars="species", var_name="series", value_name="value").assign(panel="a_runs_per_species_by_cohort").rename(columns={"species": "category"}),
    b.reset_index().melt(id_vars="stress", var_name="series", value_name="value").assign(panel="b_runs_per_stress_by_cohort").rename(columns={"stress": "category"}),
    c_all.reset_index().melt(id_vars="species", var_name="series", value_name="value").assign(panel="c_genes_per_age_class_all_genes").rename(columns={"species": "category"}),
    c_inc.reset_index().melt(id_vars="species", var_name="series", value_name="value").assign(panel="d_genes_per_age_class_include_primary").rename(columns={"species": "category"}),
])[["panel", "category", "series", "value"]]
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.4))
cohort_col = {"discovery": SKY, "validation": VERM, "reserve": GREY}
hatch = {"discovery": "", "validation": "//", "reserve": ".."}
for ax, tab, ttl, xl in [(axs[0, 0], a, "a  Runs per species", "Sequencing runs"), (axs[0, 1], b, "b  Runs per stress", "Sequencing runs")]:
    left = np.zeros(len(tab))
    for co in tab.columns:
        ax.barh(tab.index, tab[co], left=left, color=cohort_col.get(co, GREY), hatch=hatch.get(co, ""), edgecolor="k", lw=0.4, label=co)
        left += tab[co].values
    ax.set_title(ttl, loc="left"); ax.set_xlabel(xl); ax.legend(frameon=False, fontsize=7)
    ax.invert_yaxis()
agecol = {"young": VERM, "intermediate": ORANGE, "ancient": BLUE, "unresolved": GREY}
for ax, tab, ttl in [(axs[1, 0], c_all, "c  All genes"), (axs[1, 1], c_inc, "d  Primary-included genes")]:
    fr = tab.div(tab.sum(axis=1), axis=0)
    left = np.zeros(len(fr))
    for k in ["young", "intermediate", "ancient", "unresolved"]:
        if k in fr:
            ax.barh(fr.index, fr[k], left=left, color=agecol[k], edgecolor="k", lw=0.3, label=k)
            left += fr[k].values
    ax.set_title(ttl, loc="left", fontsize=8); ax.set_xlabel("Fraction of genes"); ax.invert_yaxis()
    ax.legend(frameon=False, fontsize=6.5, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.5))
fig.tight_layout()
save(fig, 1, src)
n_fig1 = f"n = sequencing runs (a,b; {len(cm)} runs listed in the frozen cohort manifest) and genes (c,d)"

# ---------------- Fig 2: primary ----------------
pf = P["lineage_heterogeneity"]["per_family"]
fam = pd.DataFrame({"family": list(pf), "rd": list(pf.values())}).sort_values("rd").reset_index(drop=True)
prim = P["primary"]
ov = P["overlap"]
src = pd.concat([
    fam.assign(panel="a_family_rd", ci_low=np.nan, ci_high=np.nan).rename(columns={"family": "label", "rd": "estimate"}),
    pd.DataFrame([{"panel": "a_pooled_primary", "label": "Mean of 9 families", "estimate": prim["estimate"], "ci_low": prim["ci"][0], "ci_high": prim["ci"][1]}]),
    pd.DataFrame([{"panel": "b_overlap_contrasts", "label": k, "estimate": v} for k, v in ov["status_counts"].items()]),
    pd.DataFrame([{"panel": "b_overlap_summary", "label": "min_young_coverage_eligible", "estimate": ov["min_young_coverage_eligible"]},
                  {"panel": "b_overlap_summary", "label": "max_smd_eligible", "estimate": ov["max_smd_eligible"]}]),
], ignore_index=True)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={"width_ratios": [2.2, 1]})
ax = axs[0]
rows = pd.concat([fam.rename(columns={"family": "label", "rd": "estimate"}).assign(ci_low=np.nan, ci_high=np.nan),
                  pd.DataFrame([{"label": "Primary: mean of families", "estimate": prim["estimate"], "ci_low": prim["ci"][0], "ci_high": prim["ci"][1]}])], ignore_index=True)
ax.axvspan(prim["ci"][0], prim["ci"][1], color=BLUE, alpha=0.12)
for i, r in enumerate(rows.itertuples()):
    if i < len(fam):
        ax.plot(r.estimate, len(rows) - 1 - i, "o", color=GREY, ms=4)
    else:
        ax.plot([r.ci_low, r.ci_high], [0, 0], color=BLUE, lw=2); ax.plot(r.estimate, 0, "D", color=BLUE, ms=6)
ax.set_yticks(np.arange(len(rows))[::-1]); ax.set_yticklabels(rows["label"], fontsize=7)
ax.axvline(0, color="k", lw=0.6)
for m in (-MARGIN, MARGIN): ax.axvline(m, color=VERM, lw=0.9, ls="--")
ax.set_title("a  Family estimates and primary result (n = 9 families)", loc="left")
ax.set_xlabel("Standardized induction RD, young minus matched ancient\n(observed, attenuated scale; dashed: margin ±0.05;\nbar/shade: 95% Student t interval, df 8)", fontsize=7.5)
ax = axs[1]
sc = ov["status_counts"]
ax.bar(list(sc), list(sc.values()), color=[BLUE, VERM][:len(sc)], edgecolor="k", lw=0.4)
for i, v in enumerate(sc.values()): ax.text(i, v + 0.4, str(v), ha="center", fontsize=8)
ax.set_ylabel("Contrasts"); ax.set_title("b  Overlap status", loc="left")
ax.set_xlabel(f"eligible: min young coverage {ov['min_young_coverage_eligible']:.2f},\nmax SMD {ov['max_smd_eligible']:.2f}; excluded: Rosaceae (cold)", fontsize=6)
ax.set_xticks(range(len(sc))); ax.set_xticklabels([s.replace("_", " ") for s in sc], fontsize=7)
fig.tight_layout()
save(fig, 2, src)

# ---------------- Fig 3: robustness ----------------
VLAB = {
    "primary": "Primary (margin 0.05; log2FC ≥ 1; FDR 0.05)",
    "S01": "S01: induction threshold log2FC ≥ 0.585",
    "S02": "S02: induction threshold log2FC ≥ 2.0",
    "S03": "S03: FDR ≤ 0.01",
    "S04": "S04: maximum SMD 0.1",
    "S05": "S05: maximum SMD 0.25",
    "S06": "S06: margin changed 0.05 → 0.03 (estimate unchanged)",
    "S13": "S13: minimum young coverage 0.8",
    "S11": "S11: ancient + intermediate comparator",
    "S12": "S12: young proteins < 80 aa excluded",
    "E1c_ancient450": "E1c: ancient = node ≥ 450 Ma",
    "E2a_min_control_1.3": "E2a: log10(1+control mean) ≥ 1.3",
    "age_error_0.1": "Age error: 10% of young swapped to ancient",
    "age_error_0.2": "Age error: 20% of young swapped to ancient",
    "age_error_0.3": "Age error: 30% of young swapped to ancient",
    "suppression_endpoint": "Suppression endpoint (log2FC ≤ −1)",
    "unmatched_rd": "Unmatched RD (confounded; descriptive)",
}
def lab(r):
    return f"{VLAB[r.test_id]} (k={int(r.n_families)})"
va = tests[tests.group.isin(["secondary_variant", "age_error"]) & tests.test_id.ne("S07")].copy()
va = va[va.status.eq("estimated") | va.status.eq("INSUFFICIENT_LINEAGES")]
va = pd.concat([tests[tests.test_id == "primary"], va, tests[tests.test_id.isin(["suppression_endpoint", "unmatched_rd"])]])
va["label"] = [lab(r) for r in va.itertuples()]
va["margin_used"] = np.where(va.test_id == "S06", 0.03, MARGIN)
lo = tests[tests.group == "leave_one_family_out"].copy()
lo["label"] = [r.description.replace("leave out family ", "drop ") + f" (k={int(r.n_families)})" for r in lo.itertuples()]
src = pd.concat([va.assign(panel="a_variants_age_error_endpoints"), lo.assign(panel="b_leave_one_family_out")])[
    ["panel", "test_id", "label", "estimate", "ci_low", "ci_high", "n_families", "status", "decision", "analysis_status", "margin_used"]]
fig, axs = plt.subplots(2, 1, figsize=(7.2, 8.6), gridspec_kw={"height_ratios": [1.45, 1]})
vv = va.reset_index(drop=True)
yy = forest(axs[0], vv); axs[0].set_title("a  Registered variants, age-error and secondary RD endpoints", loc="left", fontsize=8)
i6 = vv.index[vv.test_id == "S06"][0]
for m in (-0.03, 0.03):
    axs[0].plot([m, m], [yy[i6] - 0.35, yy[i6] + 0.35], color=VERM, lw=1.6)
forest(axs[1], pd.concat([tests[tests.test_id == "primary"].assign(label="Primary (k=9)"), lo]), color=BLUE)
axs[1].set_title("b  Leave one family out", loc="left", fontsize=8)
fig.tight_layout()
save(fig, 3, src)

# ---------------- Fig 4: strata and phylogenetic sensitivity ----------------
st = P["strata"]
rows = []
for s, d in st.items():
    for f, v in d["per_family"].items():
        rows.append({"panel": "a_stratum_family_point", "stratum": s, "label": f, "estimate": v, "ci_low": np.nan, "ci_high": np.nan, "status": d["status"], "n_families": d["n_families"]})
    tr = tests[tests.test_id == "stress_" + s].iloc[0]
    rows.append({"panel": "a_stratum_estimate", "stratum": s, "label": "stratum mean", "estimate": d["estimate"], "ci_low": tr.ci_low, "ci_high": tr.ci_high, "status": d["status"], "n_families": d["n_families"]})
sdf = pd.DataFrame(rows)
pg = tests[tests.group == "phylogenetic"].copy()
pg["label"] = pg.test_id.str.replace("pgls_", "", regex=False)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.8), gridspec_kw={"width_ratios": [1, 1.2]})
ax = axs[0]
names = list(st)
fcol = {f: c for f, c in zip(sorted(pf), [BLUE, ORANGE, GREEN, VERM, SKY, PURP, WINE, GREY, "#8c564b"])}
for i, s in enumerate(names):
    y = len(names) - 1 - i
    d = sdf[(sdf.stratum == s) & (sdf.panel == "a_stratum_family_point")]
    for r in d.itertuples():
        ax.plot(r.estimate, y + 0.0, "o", color=fcol[r.label], ms=4, alpha=0.9)
    e = sdf[(sdf.stratum == s) & (sdf.panel == "a_stratum_estimate")].iloc[0]
    if np.isfinite(e.ci_low):
        ax.plot([e.ci_low, e.ci_high], [y - 0.25, y - 0.25], color="k", lw=1.5)
    ax.plot(e.estimate, y - 0.25, "D", color="k", ms=5, mfc="k" if e.status == "estimated" else "white")
ax.set_yticks(range(len(names))[::-1])
ax.set_yticklabels([f"{s.replace('_', ' ')}\n(k={st[s]['n_families']}, {st[s]['status'].lower().replace('_', ' ')})" for s in names], fontsize=6.5)
ax.axvline(0, color="k", lw=0.6)
for m in (-MARGIN, MARGIN): ax.axvline(m, color=GREY, lw=0.8, ls="--")
ax.set_xlabel("Risk difference, young minus matched ancient")
ax.set_title("a  Stress strata", loc="left")
hs = [plt.Line2D([], [], marker="o", ls="", color=c, label=f, ms=4) for f, c in fcol.items()]
hs += [plt.Line2D([], [], marker="D", ls="", color="k", label="stratum mean"), plt.Line2D([], [], marker="D", ls="", mfc="white", color="k", label="mean, no interval")]
ax.legend(handles=hs, fontsize=5.5, frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=3)
forest(axs[1], pg, color=BLUE, ylabel_size=6, xlabel="Risk difference (young − ancient)"); axs[1].set_xticks([-0.05, 0, 0.05]); axs[1].set_title("b  PGLS sensitivity (approximate tree)", loc="left", fontsize=8)
fig.tight_layout()
save(fig, 4, pd.concat([sdf, pg.assign(panel="b_pgls")[["panel", "test_id", "label", "estimate", "ci_low", "ci_high", "n_families", "status"]]], ignore_index=True))

# ---------------- Fig 5: plug-in precision ----------------
pr = pd.DataFrame(P["power_plug_in"]["rows"])
fig, ax = plt.subplots(figsize=(4.2, 3.3))
ax.plot(pr.true_rd, pr.p_equivalent_within_margin, "o-", color=BLUE, label="P(interval inside ±0.05)")
ax.plot(pr.true_rd, pr.power_exclude_zero, "s--", color=ORANGE, label="P(interval excludes 0)")
ax.axvline(0.05, color=GREY, lw=0.8, ls=":")
ax.set_xlabel("Assumed true risk difference (observed = 0.44 × true)")
ax.set_ylabel("Probability (plug-in)")
ax.set_title("Plug-in precision, 9 families", loc="left")
ax.legend(frameon=False, fontsize=7)
fig.tight_layout()
save(fig, 5, pr.assign(attenuation=P["power_plug_in"]["attenuation_assumed"], observed_se_family_mean=P["power_plug_in"]["observed_se_of_family_mean"]))

# ---------------- manifest ----------------
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

SP = ", ".join(species_list)
ABBR = ("Abbreviations: RD, risk difference (proportion of young genes induced minus proportion of matched ancient genes induced); "
        "log2FC, log2 fold change; FDR, false discovery rate (padj); SMD, standardized mean difference of matching covariates; "
        "k, number of plant families; df, degrees of freedom; Ma, million years; PGLS, phylogenetic generalized least squares.")
caps = {
 1: (f"Fig. 1 | Design scope: sequencing runs and gene age-class composition for the species studied ({SP}). (a) Sequencing runs per species and cohort; (b) runs per stress and cohort; (c,d) fraction of genes per age class (all genes; genes included in the primary analysis). Cohorts are distinguished by colour and hatching. Counts come from the frozen cohort manifest and features table; they describe design coverage, not results and carry no interval. Exclusion reasons per run and age-quality audits are not plotted because no table of them was available. {ABBR}",
     n_fig1, "None (counts)."),
 2: ("Fig. 2 | Primary confirmatory result: on the observed (attenuated) scale, young genes are not more or less stress-inducible than matched ancient genes beyond the ±0.05 margin across nine plant families. Equivalence on the true scale is not claimed: the attenuation-corrected interval is about −0.113 to +0.010 (0.44 attenuation from the bias pilot; value from the Discussion, not plotted). (a) Standardized young-minus-ancient induction RD per plant family (grey points) and the confirmatory estimate (blue diamond) with 95% Student t interval (bar and shading, df 8); dashed lines: equivalence margin ±0.05; category: equivalent within margin. (b) Overlap status of the 24 contrasts; Rosaceae (two cold contrasts) had poor overlap and was excluded. Interval reflects variation among nine family-level estimates of measured study effects; it is not within-study replicate uncertainty and says nothing on adaptive function. Per-species and per-cluster points are not shown because they were not in the accepted synthesis tables. " + ABBR,
     "n = 9 plant families (df 8); 22 eligible of 24 contrasts; genes are the unit inside each contrast", "Bars and shading: 95% Student t interval on family means (df 8)."),
 3: ("Fig. 3 | Robustness of the primary estimate to registered analysis variants, simulated age misclassification, secondary endpoints and omission of single families (exploratory, descriptive). (a) Each label names the single changed setting; the primary row uses margin 0.05, log2FC threshold 1 and FDR 0.05. For S06 only the equivalence margin changed (0.05 → 0.03), so its estimate and interval equal the primary ones; its margin is marked by short red ticks at ±0.03, while grey dashed lines mark the primary ±0.05 margin in all rows. The continuous log2FC endpoint is on another scale and omitted (see source data); variant S07 (3 families), family-size matching and the strict-young audit lacked intervals or were not run. (b) Leave-one-family-out re-estimates (dropping Rosaceae leaves the primary unchanged because it was already excluded). Points: estimates; horizontal bars: 95% Student t intervals on family means. Sensitivity analyses are not causal decompositions; no multiplicity adjustment is shown (Holm values in source data). " + ABBR,
     "n = k plant families per row (given in labels)", "Bars: 95% Student t interval on family means; no interval where fewer families than the registered minimum."),
 4: ("Fig. 4 | Stress-stratified estimates and phylogenetic sensitivity of the young-versus-ancient induction RD (exploratory). (a) Family estimates (coloured circles, one colour per plant family) and stratum mean (black diamond); only salt (6 families) has an interval (black bar, 95% Student t); drought/osmotic (4 families), cold (1) and heat (1) are INSUFFICIENT_LINEAGES (open diamonds, no interval). Tissue, lineage-origin and duplication/de novo strata were not supported by the accepted tables and are omitted. (b) PGLS variants on species values with approximate node ages; labels give the correlation scaling (rho) and the model (ml_lambda, Pagel's lambda by maximum likelihood; brownian_lambda1; star_lambda0; measurement_error_ml); horizontal bars are 95% Student t intervals. Dashed lines: ±0.05 margin. " + ABBR,
     "n = plant families (a, k in labels); species values in (b), df = species − 1", "Bars: 95% Student t interval where shown."),
 5: ("Fig. 5 | Plug-in precision of the primary design for nine plant families: probability that the 95% interval lies inside ±0.05 (blue) or excludes zero (orange) for assumed true RDs, using the observed between-family SD and a 0.44 attenuation from the bias pilot. Planning illustration, not post-hoc power of the observed estimate; curves are analytical probabilities, not bars with SE/SD. Curves are shown for non-negative assumed true RDs only; because the plug-in calculation uses a fixed standard error and a symmetric t distribution, the curves are mirror-symmetric about a true RD of 0 (P(interval inside ±0.05) and P(interval excludes 0) at −x equal those at +x); negative values were not computed separately or plotted. " + ABBR,
     "n = 9 plant families", "Analytical plug-in probabilities from the observed SE of the family mean (0.0117) and t quantile 2.306; no sampling interval."),
}
man, srcrows = [], []
for n in range(1, 6):
    cap, nd, iv = caps[n]
    d = {"figure": f"Fig. {n}", "pdf": f"{OUT}/fig{n}.pdf", "svg": f"{OUT}/fig{n}.svg", "png": f"{OUT}/fig{n}.png",
         "source_data": f"{OUT}/fig{n}_source.tsv", "script": f"{OUT}/make_figures_patched.py"}
    d["sha256"] = {k: sha(d[k]) for k in ["pdf", "svg", "png", "source_data", "script"]}
    d.update({"caption": cap, "n_definition": nd, "interval_definition": iv, "data_kind": "real",
              "visually_reviewed": REVIEWED,
              "visual_review_note": "Re-rendered for New Phytologist revision; PNG review recorded in a later call" if not REVIEWED else "PNG opened and judged clean after revision"})
    man.append(d)
    srcrows.append({"figure": d["figure"], "source_data": d["source_data"], "sha256": d["sha256"]["source_data"],
                    "upstream": "10_synthesis/analysis/registered_tests.tsv; precision_and_scope.json" + ("; 08_protocol/cohort_manifest.tsv; features.tsv" if n == 1 else "")})
json.dump(man, open(f"{OUT}/manifest.json", "w"), indent=1)
pd.DataFrame(srcrows).to_csv(f"{OUT}/source_manifest.tsv", sep="\t", index=False)
