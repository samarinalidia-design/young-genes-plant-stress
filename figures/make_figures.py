#!/usr/bin/env python3
"""All figures of the revised manuscript, from the public repository files.

Fig. 1  Design of the analysed cohort (studies, contrasts passing the gates, gene age, genes analysed).
Fig. 2  Gene eligibility and reference genes: young-minus-ancient induction per family under the registered and the
        control-sample eligibility rule, against all and matched ancient genes; genes admitted only through reads in
        treated samples.
Fig. 3  Decomposition of the matching shift, covariate-specific matching, independent control expression (primary).
Fig. 4  Induction probability by bin of control expression, young and ancient genes.
Fig. S2 Covariate balance before and after matching (Love plot, primary design).
Fig. S6 Matching shift with the registered eligibility rule (previous Fig. 2).
Fig. S7 Decomposition and covariates with the registered eligibility rule (previous Fig. 3).
Fig. S8 Induction by control expression within each family.
Figs S1, S3-S5 are the unchanged figures of the frozen design (renumbered copies).

Usage: make_figures.py REPO_ROOT OUTDIR
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

R, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
P = lambda *a: os.path.join(R, *a)
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#d9d9d9"
BLUE, ORANGE, AQUA, YELLOW, GREY = "#257de0", "#f47230", "#00b894", "#f2a600", "#9c9c9c"
AGE = {"young": "#9dc8f7", "intermediate": "#519ced", "ancient": "#1757ac", "unresolved": "#d0d0d0"}
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK,
                     "ytick.color": INK, "axes.titlesize": 9, "axes.titlelocation": "left"})
FAM = {"Beta vulgaris": "Amaranthaceae", "Helianthus annuus": "Asteraceae", "Brassica napus": "Brassicaceae",
       "Glycine max": "Fabaceae", "Musa acuminata": "Musaceae", "Zea mays": "Poaceae", "Malus domestica": "Rosaceae",
       "Citrus sinensis": "Rutaceae", "Populus trichocarpa": "Salicaceae", "Vitis vinifera": "Vitaceae"}
SPECIES = sorted(FAM, key=lambda s: FAM[s])
EC = "results/eligibility_controls/results"
YOUNG_C, ANC_C = "#00b894", "#1757ac"


def save(fig, name, source=None):
    for ext in ("pdf", "png", "tif"):
        kw = {} if ext == "pdf" else {"dpi": 600}
        if ext == "tif":
            kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    if source is not None:
        source.to_csv(os.path.join(OUT, f"{name}_source_data.tsv"), sep="\t", index=False)
    plt.close(fig)


def clean(ax, left=False):
    for s in ("top", "right") + (("left",) if not left else ()):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)


# ---------------------------------------------------------------- Fig. 1
d = pd.read_csv(P("results/per_level_contrasts/design/design_corrected.tsv"), sep="\t")
gc = pd.read_csv(P(EC, "strata/gene_counts_no_transgenic.tsv"), sep="\t")
feat = pd.read_csv(P("results/protocol/frozen_inputs/features.tsv.gz"), sep="\t",
                   usecols=["species", "age_class", "include_primary"])
feat = feat[feat.include_primary == 1]
feat["species"] = feat.species.str.replace("_", " ")
gc["species"] = gc.species.str.replace("_", " ")
labels = [f"{s} ({FAM[s]})" for s in SPECIES]
y = np.arange(len(SPECIES))
fig, axs = plt.subplots(2, 2, figsize=(7.4, 7.4))
# a runs per species and condition
ax = axs[0, 0]
d.loc[(d.species == "Malus domestica") & (d.condition == "cold"), "condition"] = "calcium"  # BioSample: Ca vs control, both cold-stored
conds = [("control", GREY), ("salt", BLUE), ("drought_or_osmotic", ORANGE), ("cold", AQUA), ("heat", YELLOW),
         ("calcium", "#cfcfcf")]
left = np.zeros(len(SPECIES))
srcA = []
for cnd, col in conds:
    v = np.array([((d.species == s) & (d.condition == cnd)).sum() for s in SPECIES])
    ax.barh(y, v, left=left, color=col, edgecolor="white", lw=0.8, height=0.7, label={"calcium": "calcium (cold-stored fruit)"}.get(cnd, cnd.replace("_or_", "/")))
    left += v
    srcA += [dict(species=s, condition=cnd, runs=int(n)) for s, n in zip(SPECIES, v)]
ax.set_yticks(y, labels)
ax.invert_yaxis()
ax.set_xlabel("Sequencing runs")
ax.set_title("a  Runs per study and condition")
ax.legend(frameon=False, fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.45, -0.17))
clean(ax)
# b contrasts in the restored design
ax = axs[0, 1]
gr = pd.read_csv(P(EC, "extras/gate_reasons.tsv"), sep="\t")
gr["species"] = gr.species.str.replace("_", " ")
ok = np.array([((gr.species == s) & gr.passes).sum() for s in SPECIES])
few = np.array([((gr.species == s) & ~gr.passes & gr.reason.str.contains("fewer", na=False)).sum() for s in SPECIES])
bal = np.array([((gr.species == s) & ~gr.passes & ~gr.reason.str.contains("fewer", na=False)).sum() for s in SPECIES])
fail = few + bal
ax.barh(y, ok, color=BLUE, edgecolor="white", lw=0.8, height=0.7, label="passed overlap and balance gates")
ax.barh(y, few, left=ok, color=GREY, edgecolor="white", lw=0.8, height=0.7, label="failed: < 50 matched young genes")
ax.barh(y, bal, left=ok + few, color="#cfcfcf", edgecolor=GREY, hatch="////", lw=0.6, height=0.7,
        label="failed: covariate balance (SMD > 0.15)")
for yi, o, f in zip(y, ok, fail):
    ax.text(o + f + 0.4, yi, str(o + f), va="center", fontsize=7, color=INK)
ax.text(0.98, 0.02, "3 control vs 3 treated\nreplicates in every contrast", transform=ax.transAxes, ha="right",
        va="bottom", fontsize=6.5, color=MUTED)
ax.set_yticks(y, [])
ax.invert_yaxis()
ax.set_xlabel("Contrasts (one per treatment level)")
ax.set_title("b  Contrasts analysed")
ax.legend(frameon=False, fontsize=7, ncol=1, loc="upper center", bbox_to_anchor=(0.5, -0.17))
clean(ax)
# c age classes
ax = axs[1, 0]
left = np.zeros(len(SPECIES))
srcC = []
for cls in ("young", "intermediate", "ancient", "unresolved"):
    v = np.array([((feat.species == s) & (feat.age_class == cls)).sum() / (feat.species == s).sum() for s in SPECIES])
    ax.barh(y, v, left=left, color=AGE[cls], edgecolor="white", lw=0.8, height=0.7, label=cls)
    left += v
    srcC += [dict(species=s, age_class=cls, fraction=float(f)) for s, f in zip(SPECIES, v)]
ax.set_yticks(y, labels)
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xlabel("Fraction of gene models (coding-model filter passed)")
ax.set_title("c  Gene age classes")
ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center", bbox_to_anchor=(0.45, -0.17))
clean(ax)
# d genes per contrast entering the comparison (median over gate-passing contrasts)
ax = axs[1, 1]
srcD = []
for col, key, mk, lab in ((AGE["ancient"], "ancient_eligible", "s", "ancient, eligible"),
                          (AGE["young"], "young_eligible", "o", "young, eligible"),
                          (BLUE, "young_matched", "D", "young, matched")):
    v = np.array([gc[(gc.species == s) & gc.passes_gates][key].median() if ((gc.species == s) & gc.passes_gates).any()
                  else np.nan for s in SPECIES])
    ax.scatter(v, y, marker=mk, s=28, color=col, edgecolor=INK if key == "young_eligible" else "white", lw=0.6,
               label=lab, zorder=3)
    srcD += [dict(species=s, quantity=key, median_per_contrast=float(x)) for s, x in zip(SPECIES, v)]
ax.set_xscale("log")
ax.set_yticks(y, [])
ax.invert_yaxis()
ax.grid(axis="x", color=GRID, lw=0.5)
ax.set_xlabel("Genes per contrast (median; log scale)")
ax.set_title("d  Genes entering the comparison")
ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.17))
clean(ax)
ax.text(0.98, 0.33, "Rosaceae, Vitaceae: no contrast\npassed the gates (not shown)", transform=ax.transAxes, ha="right", fontsize=6.5,
        color=MUTED)
fig.tight_layout()
save(fig, "Fig1", pd.concat([pd.DataFrame(srcA).assign(panel="a"),
                              pd.DataFrame([dict(species=s, passed=int(o), failed_too_few_young=int(a), failed_balance=int(b))
                                            for s, o, a, b in zip(SPECIES, ok, few, bal)]).assign(panel="b"),
                              pd.DataFrame(srcC).assign(panel="c"), pd.DataFrame(srcD).assign(panel="d")]))

# ---------------------------------------------------------------- Fig. 2 (matching shift)


def load(p):
    s = json.load(open(p))["all_young"]
    return s, pd.DataFrame(s["families"]).T


def shift_panel(ax, s, fam, order, title):
    yy = {f: i for i, f in enumerate(order)}
    for f in order:
        u, m = fam.loc[f, "rd_unmatched"] * 100, fam.loc[f, "rd"] * 100
        ax.plot([u, m], [yy[f]] * 2, color=GRID, lw=2, zorder=1)
        ax.scatter(u, yy[f], marker="s", s=40, color=ORANGE, edgecolor="white", lw=1.2, zorder=3)
        ax.scatter(m, yy[f], marker="o", s=46, color=BLUE, edgecolor="white", lw=1.2, zorder=3)
    ym = len(order) + 0.9
    for key, col, mk in (("rd_unmatched", ORANGE, "s"), ("rd", BLUE, "o")):
        e = s[key]
        ax.plot([e["ci_low"] * 100, e["ci_high"] * 100], [ym] * 2, color=col, lw=2, zorder=2)
        ax.scatter(e["estimate"] * 100, ym, marker=mk, s=64, color=col, edgecolor="white", lw=1.2, zorder=3)
    sh = s["paired_shift"]
    ax.text(-10.5, ym + 1.25, f"Shift {sh['estimate']*100:+.1f} points (95% CI {sh['ci_low']*100:+.1f} to "
            f"{sh['ci_high']*100:+.1f});\nnegative in {sh['families_negative']} of {s['k']} families", va="top",
            fontsize=7, color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=1.5), zorder=5)
    ax.axvline(0, color=MUTED, lw=0.8, zorder=0)
    ax.set_yticks(list(range(len(order))) + [ym], order + ["Mean of families (95% CI)"])
    ax.set_ylim(-0.7, ym + 2.6)
    ax.invert_yaxis()
    ax.set_title(title)
    clean(ax)


s1, f1 = load(P("results/per_level_contrasts/results/frozen/summary_pooled.json"))
s2, f2 = load(P("results/per_level_contrasts/results/strata/summary_no_transgenic.json"))
order = list(f2.sort_values("rd").index)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.6), sharex=True)
shift_panel(axs[0], s2, f2, order, "a  Treatment levels analysed separately")
shift_panel(axs[1], s1, f1, order, "b  Treatment levels pooled within studies")
axs[1].set_yticklabels([])
fig.supxlabel("Young minus ancient induction (percentage points)", fontsize=8, y=0.075)
fig.legend(handles=[plt.Line2D([], [], marker="s", ls="", color=ORANGE, label="Reference: all eligible ancient genes"),
                    plt.Line2D([], [], marker="o", ls="", color=BLUE, label="Reference: matched ancient genes")],
           loc="lower center", ncol=2, frameon=False, fontsize=8)
fig.text(0.99, 0.995, "Registered eligibility rule (>= 10 reads in >= 3 samples of either arm)", ha="right", va="top",
         fontsize=7, color=MUTED)
fig.tight_layout(rect=(0, 0.09, 1, 0.97))
save(fig, "FigS6", pd.concat([pd.DataFrame(dict(design=dn, family=order, rd_unmatched=[f.loc[x, "rd_unmatched"] for x in order],
                                                rd_matched=[f.loc[x, "rd"] for x in order]))
                              for dn, f in (("restored", f2), ("frozen", f1))]))

# ---------------------------------------------------------------- Figs 3 and S7 (what produces the shift)
NUM = {4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}


def fig3(r3, ib, name, pk=None, rule=""):
    dec, cv = r3["decomposition"], r3["covariate_variants"]
    rows = [("a", "Total shift", dec["shift_total"]), ("a", "Reference genes: all → matched ancient", dec["shift_reference"]),
            ("a", "Young genes: all → matched young", dec["shift_composition"])]
    for key, lab in (("all4", "All four covariates"), ("control_only", "Control expression only"),
                     ("cum_control_length", "+ coding length"), ("cum_control_length_gc", "+ GC content"),
                     ("length_only", "Coding length only"), ("gc_only", "GC content only"),
                     ("mappability_only", "Mappability only"), ("no_control", "All except control expression")):
        rows.append(("b", lab, cv[key]["shift"]))
    if pk is not None:
        rows.append(("b", "Counts per kb, control expression only", pk["perkb_control_only"]["shift"]))
        rows.append(("b", "Counts per kb, all four covariates", pk["perkb_all_four"]["shift"]))
    for key, lab in (("same_control", "Expression from the contrast's controls"),
                     ("independent_control", "Expression from independent controls")):
        rows.append(("c", lab, ib[key]["shift"]))
    fam_c = {k: {f: ib[k]["matched"]["families"][f] - ib[k]["unmatched"]["families"][f] for f in ib[k]["matched"]["families"]}
             for k in ib}
    fig, axs = plt.subplots(3, 1, figsize=(6.6, 5.8), sharex=True, gridspec_kw={"height_ratios": [3, 8 + (2 if pk is not None else 0), 2.4]})
    titles = {"a": f"a  Decomposition of the shift ({NUM[dec['shift_total']['k']]} families)",
              "b": f"b  Matching on subsets of covariates ({NUM[dec['shift_total']['k']]} families)",
              "c": f"c  Source of control expression ({NUM[ib['same_control']['shift']['k']]} families)"}
    src = []
    for ax, panel in zip(axs, "abc"):
        sub = [r for r in rows if r[0] == panel]
        for i, (_, lab, e) in enumerate(sub):
            ax.plot([e["ci_low"] * 100, e["ci_high"] * 100], [i, i], color=BLUE, lw=2)
            ax.scatter(e["estimate"] * 100, i, s=40, color=BLUE, edgecolor="white", lw=1.2, zorder=3)
            src.append(dict(panel=panel, analysis=lab, estimate=e["estimate"], ci_low=e["ci_low"], ci_high=e["ci_high"]))
            if panel == "c":
                k = ("same_control", "independent_control")[i]
                v = np.array(list(fam_c[k].values())) * 100
                ax.scatter(v, np.full(len(v), i) + np.linspace(-0.18, 0.18, len(v)), s=10, color=GREY, zorder=2)
        ax.set_yticks(range(len(sub)), [r[1] for r in sub])
        ax.set_ylim(len(sub) - 0.4, -0.6)
        ax.axvline(0, color=MUTED, lw=0.8, zorder=0)
        ax.set_title(titles[panel])
        clean(ax)
    axs[-1].set_xlabel("Change after matching in young minus ancient induction (percentage points)", fontsize=7.5)
    if rule:
        fig.text(0.99, 0.995, rule, ha="right", va="top", fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0, 1, 0.98 if rule else 1))
    save(fig, name, pd.DataFrame(src))



fig3(json.load(open(P(EC, "diagnostics/r3_summary_no_transgenic.json"))),
     json.load(open(P(EC, "diagnostics/r3_independent_baseline_no_transgenic.json"))), "Fig3",
     json.load(open(P(EC, "extras/per_kb_and_independent.json"))))
fig3(json.load(open(P("results/matching_diagnostics/results/r3_summary_no_transgenic.json"))),
     json.load(open(P("results/matching_diagnostics/results/r3_independent_baseline_no_transgenic.json"))), "FigS7",
     rule="Registered eligibility rule (>= 10 reads in >= 3 samples of either arm)")

# ---------------------------------------------------------------- Fig. S2 (Love plot)
c3 = pd.read_csv(P(EC, "diagnostics/r3_contrasts_no_transgenic.tsv"), sep="\t")
NAMES = [("control", "log10(1 + control mean expression)"), ("length", "log10 coding-sequence length"),
         ("gc", "GC content"), ("mappability", "Mappability")]
rng = np.random.default_rng(1)
fig, ax = plt.subplots(figsize=(6.4, 2.9))
for i, (k, _) in enumerate(NAMES):
    for col, suf, mk, off in ((ORANGE, "before", "s", -0.15), (BLUE, "after", "o", 0.15)):
        v = c3[f"{k}_{suf}"].to_numpy()
        ax.scatter(v, np.full(len(v), i + off) + rng.uniform(-0.05, 0.05, len(v)), s=10, marker=mk, color=col,
                   alpha=0.45, lw=0)
        ax.scatter(v.mean(), i + off, s=60, marker=mk, color=col, edgecolor="white", lw=1.2, zorder=3)
for x in (-0.15, 0.15):
    ax.axvline(x, color=MUTED, lw=0.6, ls=(0, (3, 3)))
ax.axvline(0, color=MUTED, lw=0.8)
ax.set_yticks(range(len(NAMES)), [n for _, n in NAMES])
ax.invert_yaxis()
ax.set_xlabel("Standardized mean difference, young minus ancient")
clean(ax)
fig.legend(handles=[plt.Line2D([], [], marker="s", ls="", color=ORANGE, label="Before matching"),
                    plt.Line2D([], [], marker="o", ls="", color=BLUE, label="After matching")],
           loc="lower center", ncol=2, frameon=False, fontsize=8)
fig.text(0.99, 0.995, "Control-sample eligibility rule (primary)", ha="right", va="top", fontsize=7, color=MUTED)
fig.tight_layout(rect=(0, 0.08, 1, 0.95))
save(fig, "FigS2", c3[["species", "contrast"] + [f"{k}_{s}" for k, _ in NAMES for s in ("before", "after")]])
# ---------------------------------------------------------------- Fig. 2 (eligibility rule and reference genes)
ex = json.load(open(P(EC, "extras/primary_extras.json")))
cells = ex["two_by_two_primary_set"]["cells"]
ORDER2 = sorted(cells["controls_matched"]["families"], key=lambda f: cells["controls_matched"]["families"][f])
VAR = [("registered_unmatched", ORANGE, "s", "none", "Registered rule, all ancient genes"),
       ("registered_matched", BLUE, "o", "none", "Registered rule, matched ancient genes"),
       ("controls_unmatched", ORANGE, "s", "full", "Control-sample rule, all ancient genes"),
       ("controls_matched", BLUE, "o", "full", "Control-sample rule, matched ancient genes (primary)")]
fig, axs = plt.subplots(1, 2, figsize=(7.4, 4.4), gridspec_kw={"width_ratios": [1.35, 1]})
ax = axs[0]
off = dict(zip([v[0] for v in VAR], (-0.24, -0.08, 0.08, 0.24)))
src2 = []
ym = len(ORDER2) + 0.9
for key, col, mk, fill, lab in VAR:
    fams = cells[key]["families"]
    for i, f in enumerate(ORDER2):
        ax.scatter(fams[f] * 100, i + off[key], marker=mk, s=34, color=col if fill == "full" else "white",
                   edgecolor=col, lw=1.2, zorder=3)
        src2.append(dict(panel="a", family=f, analysis=key, estimate=fams[f]))
    e = cells[key]
    ax.plot([e["ci_low"] * 100, e["ci_high"] * 100], [ym + off[key] * 2] * 2, color=col, lw=1.6, zorder=2)
    ax.scatter(e["estimate"] * 100, ym + off[key] * 2, marker=mk, s=46, color=col if fill == "full" else "white",
               edgecolor=col, lw=1.4, zorder=3, label=lab)
    src2.append(dict(panel="a", family="mean of families", analysis=key, estimate=e["estimate"], ci_low=e["ci_low"],
                     ci_high=e["ci_high"]))
for i in range(len(ORDER2)):
    ax.axhline(i + 0.5, color=GRID, lw=0.4, zorder=0)
ax.axvline(0, color=MUTED, lw=0.8, zorder=0)
ax.set_yticks(list(range(len(ORDER2))) + [ym], ORDER2 + ["Mean of families\n(95% CI)"])
ax.set_ylim(-0.6, ym + 0.8)
ax.invert_yaxis()
ax.set_xlabel("Young minus ancient induction (percentage points)")
ax.set_title("a  Eligibility rule and reference genes")
ax.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=1)
clean(ax)
ax = axs[1]
fm = ex["admitted_only_by_treated"]["family_means"]
for j, (meas, title) in enumerate((("share", "of eligible genes"), ("share_induced", "of induced genes"))):
    for f_i, f in enumerate(ORDER2):
        a_, y_ = fm[f"{meas}|ancient"][f] * 100, fm[f"{meas}|young"][f] * 100
        yy = f_i + (-0.15 if j == 0 else 0.15)
        ax.plot([a_, y_], [yy, yy], color=GRID, lw=1.6, zorder=1)
        ax.scatter(a_, yy, marker="s" if j == 0 else "D", s=26, color=ANC_C, edgecolor="white", lw=0.8, zorder=3)
        ax.scatter(y_, yy, marker="s" if j == 0 else "D", s=26, color=YOUNG_C, edgecolor="white", lw=0.8, zorder=3)
        src2 += [dict(panel="b", family=f, measure=meas, age="ancient", value=fm[f"{meas}|ancient"][f]),
                 dict(panel="b", family=f, measure=meas, age="young", value=fm[f"{meas}|young"][f])]
for i in range(len(ORDER2)):
    ax.axhline(i + 0.5, color=GRID, lw=0.4, zorder=0)
ax.set_yticks(range(len(ORDER2)), [])
ax.set_ylim(-0.6, ym + 0.8)
ax.invert_yaxis()
ax.set_xlim(0, 70)
ax.set_xlabel("Genes eligible only through reads\nin treated samples (%)")
ax.set_title("b  Genes admitted by treated reads only")
ax.legend(handles=[plt.Line2D([], [], marker="s", ls="", color=MUTED, label="% of eligible genes"),
                   plt.Line2D([], [], marker="D", ls="", color=MUTED, label="% of induced genes"),
                   plt.Line2D([], [], marker="o", ls="", color=YOUNG_C, label="young genes"),
                   plt.Line2D([], [], marker="o", ls="", color=ANC_C, label="ancient genes")],
          frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
clean(ax)
fig.tight_layout()
save(fig, "Fig2", pd.DataFrame(src2))

# ---------------------------------------------------------------- Fig. 4 (induction by control expression)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
src4 = []
YMAX = 30
for ax, (fn, title) in zip(axs, (("fig4_own_controls.tsv", "a  Control expression of the contrast"),
                                 ("fig4_independent_controls.tsv", "b  Control expression of other control groups"))):
    t = pd.read_csv(P(EC, "extras", fn), sep="\t")
    labs = list(dict.fromkeys(t.sort_values("bin").label))
    pos = {l: i for i, l in enumerate(labs)}
    for age, col, mk, dx in (("ancient", ANC_C, "s", -0.1), ("young", YOUNG_C, "o", 0.1)):
        h = t[(t.age == age) & t.rate.notna()].sort_values("bin")
        x = np.array([pos[l] for l in h.label]) + dx
        ax.plot(x, h.rate * 100, color=col, lw=1.4, zorder=2)
        hi = h.ci_high.to_numpy() * 100
        ax.vlines(x, h.ci_low.clip(lower=0) * 100, np.minimum(hi, YMAX), color=col, lw=1.2, zorder=2)
        for xi, v in zip(x, hi):
            if v > YMAX:
                ax.annotate("", xy=(xi, YMAX + 0.2), xytext=(xi, YMAX - 2.2),
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=7), zorder=4)
        ax.scatter(x, h.rate * 100, marker=mk, s=30, color=col, edgecolor="white", lw=0.8, zorder=3,
                   label=f"{age} genes")
        src4 += [dict(panel=title[0], age=age, bin=r.label, rate=r.rate, ci_low=r.ci_low, ci_high=r.ci_high,
                      families=r.families, n_genes=r.n_genes) for r in h.itertuples()]
    tab = {age: t[t.age == age].set_index("label") for age in ("young", "ancient")}
    for row, (lab, fn_) in enumerate((("young n", lambda l: f"{int(tab['young'].n_genes.get(l, 0))}"),
                                      ("ancient n", lambda l: f"{int(tab['ancient'].n_genes.get(l, 0)) / 1000:.0f}k"),
                                      ("families y/a", lambda l: f"{int(tab['young'].families.get(l, 0))}/"
                                                                 f"{int(tab['ancient'].families.get(l, 0))}"))):
        yy = -0.2 - 0.075 * row
        for l, i in pos.items():
            ax.text(i, yy, fn_(l), transform=ax.get_xaxis_transform(), ha="center", fontsize=5.8, color=MUTED)
        if title.startswith("a"):
            ax.text(-0.04, yy, lab, transform=ax.transAxes, ha="right", fontsize=5.8, color=MUTED)
    ax.set_xticks(range(len(labs)), [l.replace("-", "–\n") for l in labs], fontsize=6.3)
    ax.set_xlim(-0.6, len(labs) - 0.4)
    ax.set_ylim(0, YMAX + 1)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_title(title)
    clean(ax, left=True)
axs[0].set_ylabel("Induced genes (%; family mean, 95% CI)")
fig.supxlabel("Mean control expression (normalized counts)", fontsize=8, y=0.01)
axs[0].legend(frameon=False, fontsize=7, loc="upper right")
fig.tight_layout(rect=(0.03, 0.02, 1, 1))
save(fig, "Fig4", pd.DataFrame(src4))

# ---------------------------------------------------------------- Fig. S8 (Fig. 4a within families)
pf = pd.read_csv(P(EC, "extras/fig4_per_family.tsv"), sep="\t")
lab = pd.read_csv(P(EC, "extras/fig4_own_controls.tsv"), sep="\t").drop_duplicates("bin").set_index("bin").label
wt = json.load(open(P(EC, "extras/within_family_trend.json")))["per_family"]
fams = sorted(pf.family.unique())
fig, axs = plt.subplots(2, 4, figsize=(7.4, 3.9), sharex=True, sharey=True)
bins = sorted(pf.bin.unique())
for ax, f in zip(axs.flat, fams):
    for age, col, mk in (("ancient", ANC_C, "s"), ("young", YOUNG_C, "o")):
        h = pf[(pf.family == f) & (pf.age == age)].sort_values("bin")
        ax.plot(h.bin, h.rate * 100, color=col, lw=1.2, marker=mk, ms=3.5, mec="white", mew=0.5)
    rr = wt[f]
    ax.set_title(f"{f}\nρ anc {rr['ancient']['rho']:+.2f}, young {rr.get('young', {}).get('rho', float('nan')):+.2f}",
                 fontsize=7)
    ax.grid(axis="y", color=GRID, lw=0.5)
    clean(ax, left=True)
for ax in axs[1]:
    ax.set_xticks(bins, [lab[b] for b in bins], rotation=90, fontsize=6)
fig.supylabel("Induced genes (%, mean of contrasts)", fontsize=8)
fig.supxlabel("Mean control expression (normalized counts)", fontsize=8)
fig.legend(handles=[plt.Line2D([], [], marker="s", color=ANC_C, label="ancient genes"),
                    plt.Line2D([], [], marker="o", color=YOUNG_C, label="young genes")],
           loc="upper right", ncol=2, frameon=False, fontsize=7)
fig.text(0.01, 0.995, "Control-sample eligibility rule (primary); bins with >= 10 genes per contrast",
         ha="left", va="top", fontsize=7, color=MUTED)
fig.tight_layout(rect=(0, 0, 1, 0.95))
save(fig, "FigS8", pf)

print("done")
