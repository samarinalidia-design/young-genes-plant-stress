#!/usr/bin/env python3
"""Fig. 5 (revision 2): family-level young-minus-ancient induction RD before and after matching, frozen pooled
design (a) and corrected stratified design (b). Usage: make_fig_shift.py FROZEN.json CORRECTED.json OUTPREFIX"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#1f1f1f", "#6b6b6b", "#d9d9d9"


def load(p):
    s = json.load(open(p))["all_young"]
    return s, pd.DataFrame(s["families"]).T


def panel(ax, s, fam, order, title):
    y = {f: i for i, f in enumerate(order)}
    for f in order:
        u, m = fam.loc[f, "rd_unmatched"] * 100, fam.loc[f, "rd"] * 100
        ax.plot([u, m], [y[f], y[f]], color=GRID, lw=2, zorder=1)
        ax.scatter(u, y[f], marker="s", s=46, color=ORANGE, edgecolor="white", lw=1.5, zorder=3)
        ax.scatter(m, y[f], marker="o", s=52, color=BLUE, edgecolor="white", lw=1.5, zorder=3)
    yy = len(order) + 0.9
    for key, col, mk in (("rd_unmatched", ORANGE, "s"), ("rd", BLUE, "o")):
        e = s[key]
        ax.plot([e["ci_low"] * 100, e["ci_high"] * 100], [yy, yy], color=col, lw=2, zorder=2)
        ax.scatter(e["estimate"] * 100, yy, marker=mk, s=70, color=col, edgecolor="white", lw=1.5, zorder=3)
    sh = s["paired_shift"]
    ax.text(-10.5, yy + 1.25, f"Paired shift {sh['estimate']*100:+.1f} pp\n(95% CI {sh['ci_low']*100:+.1f} to "
            f"{sh['ci_high']*100:+.1f}; {sh['families_negative']}/{s['k']} families negative)",
            va="top", ha="left", fontsize=7.5, color=INK, zorder=5,
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    ax.axvline(0, color=MUTED, lw=0.8, zorder=0)
    for x in (-5, 5):
        ax.axvline(x, color=MUTED, lw=0.6, ls=(0, (3, 3)), zorder=0)
    ax.set_yticks(list(range(len(order))) + [yy])
    ax.set_yticklabels(order + ["Mean of families (95% CI)"], fontsize=8, color=INK)
    ax.set_ylim(-0.7, yy + 2.6)
    ax.invert_yaxis()
    ax.set_title(title, fontsize=9, color=INK, loc="left")
    ax.tick_params(axis="x", labelsize=8, colors=INK)
    ax.tick_params(axis="y", length=0)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)


def main(fz, cr, out):
    s1, f1 = load(fz)
    s2, f2 = load(cr)
    order = list(f1.sort_values("rd").index)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.8), sharex=True)
    panel(axs[0], s1, f1, order, "(a) Frozen design: time and dose pooled")
    panel(axs[1], s2, f2, order, "(b) Corrected design: strata restored")
    axs[1].set_yticklabels([])
    h = [plt.Line2D([], [], marker="s", ls="", color=ORANGE, label="Before matching (all eligible genes)"),
         plt.Line2D([], [], marker="o", ls="", color=BLUE, label="After matching (primary estimator)")]
    fig.supxlabel("Young minus ancient induction (percentage points)", fontsize=8, color=INK, y=0.075)
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    for ext in ("pdf", "png", "tif"):
        fig.savefig(f"{out}.{ext}", dpi=600 if ext != "pdf" else None)
    rows = []
    for design, s, f in (("frozen", s1, f1), ("corrected", s2, f2)):
        for fam_name in order:
            rows.append(dict(design=design, family=fam_name, rd_unmatched=f.loc[fam_name, "rd_unmatched"],
                             rd_matched=f.loc[fam_name, "rd"]))
    pd.DataFrame(rows).to_csv(f"{out}_source_data.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:4])
