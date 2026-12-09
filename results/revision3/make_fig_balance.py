#!/usr/bin/env python3
"""Fig. S2: covariate balance (Love plot). Standardized mean difference, young minus ancient, per contrast before
matching (all eligible genes) and after matching (cell reweighting), corrected design.
Usage: make_fig_balance.py r3_contrasts_no_transgenic.tsv OUTPREFIX"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1f1f1f", "#6b6b6b"
NAMES = [("control", "log10(1 + control mean expression)"), ("length", "log10 coding-sequence length"),
         ("gc", "GC content"), ("mappability", "Mappability")]
d = pd.read_csv(sys.argv[1], sep="\t")
rng = np.random.default_rng(1)
fig, ax = plt.subplots(figsize=(6.4, 2.9))
for i, (k, lab) in enumerate(NAMES):
    for col, suf, mk, off in ((ORANGE, "before", "s", -0.15), (BLUE, "after", "o", 0.15)):
        v = d[f"{k}_{suf}"].to_numpy()
        ax.scatter(v, np.full(len(v), i + off) + rng.uniform(-0.05, 0.05, len(v)), s=10, marker=mk, color=col,
                   alpha=0.45, lw=0)
        ax.scatter(v.mean(), i + off, s=60, marker=mk, color=col, edgecolor="white", lw=1.2, zorder=3)
for x in (-0.15, 0.15):
    ax.axvline(x, color=MUTED, lw=0.6, ls=(0, (3, 3)))
ax.axvline(0, color=MUTED, lw=0.8)
ax.set_yticks(range(len(NAMES)))
ax.set_yticklabels([n for _, n in NAMES], fontsize=8, color=INK)
ax.invert_yaxis()
ax.set_xlabel("Standardized mean difference, young minus ancient", fontsize=8, color=INK)
ax.tick_params(axis="x", labelsize=8)
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
h = [plt.Line2D([], [], marker="s", ls="", color=ORANGE, label="Before matching"),
     plt.Line2D([], [], marker="o", ls="", color=BLUE, label="After matching")]
fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0.08, 1, 1))
for ext in ("pdf", "png", "tif"):
    kw = {"dpi": 600} if ext != "pdf" else {}
    if ext == "tif":
        kw["pil_kwargs"] = {"compression": "tiff_lzw"}
    fig.savefig(f"{sys.argv[2]}.{ext}", **kw)
d[["species", "contrast"] + [f"{k}_{s}" for k, _ in NAMES for s in ("before", "after")]].to_csv(
    f"{sys.argv[2]}_source_data.tsv", sep="\t", index=False)
