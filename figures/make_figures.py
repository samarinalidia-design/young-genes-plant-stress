#!/usr/bin/env python3
"""All figures of the revised manuscript, from the public repository files.

Fig. 1  Design of the analysed cohort (validation studies, restored contrasts, gene age, genes analysed).
Fig. 2  Young-minus-ancient induction per family before and after matching (frozen and restored designs).
Fig. 3  What produces the shift: decomposition, covariate-specific matching, independent control expression.
Fig. S2 Covariate balance before and after matching (Love plot).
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
gc = pd.read_csv(P("results/per_level_contrasts/results/strata/gene_counts_no_transgenic.tsv"), sep="\t")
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
conds = [("control", GREY), ("salt", BLUE), ("drought_or_osmotic", ORANGE), ("cold", AQUA), ("heat", YELLOW)]
left = np.zeros(len(SPECIES))
srcA = []
for cnd, col in conds:
    v = np.array([((d.species == s) & (d.condition == cnd)).sum() for s in SPECIES])
    ax.barh(y, v, left=left, color=col, edgecolor="white", lw=0.8, height=0.7, label=cnd.replace("_or_", "/"))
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
ok = np.array([((gc.species == s) & gc.passes_gates).sum() for s in SPECIES])
fail = np.array([((gc.species == s) & ~gc.passes_gates).sum() for s in SPECIES])
ax.barh(y, ok, color=BLUE, edgecolor="white", lw=0.8, height=0.7, label="passed overlap and balance gates")
ax.barh(y, fail, left=ok, color=GREY, edgecolor="white", lw=0.8, height=0.7, label="failed gates")
for yi, o, f in zip(y, ok, fail):
    ax.text(o + f + 0.4, yi, str(o + f), va="center", fontsize=7, color=INK)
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
ax.text(0.98, 0.33, "Rosaceae: no contrast passed\nthe gates (not shown)", transform=ax.transAxes, ha="right", fontsize=6.5,
        color=MUTED)
fig.tight_layout()
save(fig, "Fig1", pd.concat([pd.DataFrame(srcA).assign(panel="a"),
                              pd.DataFrame([dict(species=s, passed=int(o), failed=int(f)) for s, o, f in
                                            zip(SPECIES, ok, fail)]).assign(panel="b"),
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
fig.tight_layout(rect=(0, 0.09, 1, 1))
save(fig, "Fig2", pd.concat([pd.DataFrame(dict(design=dn, family=order, rd_unmatched=[f.loc[x, "rd_unmatched"] for x in order],
                                                rd_matched=[f.loc[x, "rd"] for x in order]))
                              for dn, f in (("restored", f2), ("frozen", f1))]))

# ---------------------------------------------------------------- Fig. 3 (what produces the shift)
r3 = json.load(open(P("results/matching_diagnostics/results/r3_summary_no_transgenic.json")))
ib = json.load(open(P("results/matching_diagnostics/results/r3_independent_baseline_no_transgenic.json")))
dec, cv = r3["decomposition"], r3["covariate_variants"]
rows = [("a", "Total shift", dec["shift_total"]), ("a", "Reference genes: all → matched ancient", dec["shift_reference"]),
        ("a", "Young genes: all → matched young", dec["shift_composition"])]
for key, lab in (("all4", "All four covariates"), ("control_only", "Control expression only"),
                 ("cum_control_length", "+ coding length"), ("cum_control_length_gc", "+ GC content"),
                 ("length_only", "Coding length only"), ("gc_only", "GC content only"),
                 ("mappability_only", "Mappability only"), ("no_control", "All except control expression")):
    rows.append(("b", lab, cv[key]["shift"]))
for key, lab in (("same_control", "Expression from the contrast's controls"),
                 ("independent_control", "Expression from independent controls")):
    rows.append(("c", lab, ib[key]["shift"]))
fam_c = {k: {f: ib[k]["matched"]["families"][f] - ib[k]["unmatched"]["families"][f] for f in ib[k]["matched"]["families"]}
         for k in ib}
fig, axs = plt.subplots(3, 1, figsize=(6.6, 5.8), sharex=True, gridspec_kw={"height_ratios": [3, 8, 2.4]})
titles = {"a": "a  Decomposition of the shift (nine families)",
          "b": "b  Matching on subsets of covariates (nine families)",
          "c": "c  Source of control expression (five families)"}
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
axs[-1].set_xlabel("Shift caused by matching (percentage points)")
fig.tight_layout()
save(fig, "Fig3", pd.DataFrame(src))

# ---------------------------------------------------------------- Fig. S2 (Love plot)
c3 = pd.read_csv(P("results/matching_diagnostics/results/r3_contrasts_no_transgenic.tsv"), sep="\t")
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
fig.tight_layout(rect=(0, 0.08, 1, 1))
save(fig, "FigS2", c3[["species", "contrast"] + [f"{k}_{s}" for k, _ in NAMES for s in ("before", "after")]])
print("done")
