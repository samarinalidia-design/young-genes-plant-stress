#!/usr/bin/env python3
"""Revision wrapper: takes the previous accepted figure script (/previous/figures/make_figures.py),
applies exactly four text patches (Fig. 2 caption qualifier and x-label, Fig. 5 caption symmetry
statement, script path), writes figures/make_figures_patched.py and runs it. No data, table or
number is changed. Run from /work."""
import runpy, sys

src = open("/previous/figures/make_figures.py", encoding="utf-8").read()
SYM = ("Curves are shown for non-negative assumed true RDs only; because the plug-in calculation uses a fixed standard error "
       "and a symmetric t distribution, the curves are mirror-symmetric about a true RD of 0 (P(interval inside ±0.05) and "
       "P(interval excludes 0) at −x equal those at +x); negative values were not computed separately or plotted. ")
patches = [
    ("young genes are not more or less stress-inducible than matched ancient genes beyond the ±0.05 margin across nine plant families. (a)",
     "on the observed (attenuated) scale, young genes are not more or less stress-inducible than matched ancient genes beyond the ±0.05 margin across nine plant families. "
     "Equivalence on the true scale is not claimed: the attenuation-corrected interval is about −0.113 to +0.010 (0.44 attenuation from the bias pilot; value from the Discussion, not plotted). (a)"),
    ('"Standardized induction RD, young minus matched ancient\\n(dashed: margin ±0.05; bar/shade: 95% Student t interval, df 8)"',
     '"Standardized induction RD, young minus matched ancient\\n(observed, attenuated scale; dashed: margin ±0.05;\\nbar/shade: 95% Student t interval, df 8)"'),
    ("Planning illustration, not post-hoc power of the observed estimate; curves are analytical probabilities, not bars with SE/SD. ",
     "Planning illustration, not post-hoc power of the observed estimate; curves are analytical probabilities, not bars with SE/SD. " + SYM),
    ('f"{OUT}/make_figures.py"', 'f"{OUT}/make_figures_patched.py"'),
]
for old, new in patches:
    if src.count(old) != 1:
        sys.exit(f"patch target not found exactly once: {old[:60]}")
    src = src.replace(old, new)
open("figures/make_figures_patched.py", "w", encoding="utf-8").write(src)
runpy.run_path("figures/make_figures_patched.py", run_name="__main__")
