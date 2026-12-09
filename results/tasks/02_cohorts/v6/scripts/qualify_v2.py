#!/usr/bin/env python3
"""v2 cohort lock (revision D1). Runs scripts/qualify_v1.py (the unchanged v1 qualification, copied from the
previous version) with its cohort-assignment block replaced by an outcome-independent eligibility rule and a
redraw of validation/reserve. No expression data are used.
Usage: qualify_v2.py CATALOG PROTOCOL OUTDIR"""
import sys, os, json

here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "qualify_v1.py")).read()
A = "# ---------- cohort assignment (metadata only) ----------"
B = "# ---------- tables ----------"
i, j = src.index(A), src.index(B)

NEW = r'''
# ---------- v2: eligibility rule + assignment (metadata only) ----------
# Eligibility rule (owner decision D1): a species enters a cohort only if a canonical features.tsv reference with
# a young-eligible gene class can be expected from 03_age. 03_age has not run, so the rule is applied
# conservatively: species outside the primary-land-plant stratum (bryophytes) and species whose features are
# conditional on 03_age (Phoenix dactylifera, Camellia sinensis) are excluded until 03_age supplies features.
NONPRIMARY_FAMILIES = {"Marchantiaceae", "Funariaceae"}
CONDITIONAL_SPECIES = {"Phoenix dactylifera", "Camellia sinensis"}
INELIG = {sp for sp, f in FAM.items() if f in NONPRIMARY_FAMILIES} | CONDITIONAL_SPECIES
CAP_RES = 150e9

def _ents(arms):
    ea = defaultdict(list)
    for a in arms: ea[comp[a["study"]]].append(a)
    em = {e: min(s for s, c in comp.items() if c == e) for e in ea}
    ef = defaultdict(set)
    for e, A_ in ea.items():
        for a in A_: ef[e].add(FAM[a["species"]])
    return ea, em, ef

def _bytes(ea):
    rb_ = df.set_index("run").bytes
    out_ = {}
    for e, A_ in ea.items():
        runs = set(); [runs.update(a["trt_runs"] + a["ctl_runs"]) for a in A_]
        out_[e] = float(rb_.loc[list(runs)].sum())
    return out_

# (1) reproduce v1 assignment on the full strict set: discovery membership is kept from v1
ent_arms, ent_min, ent_fam = _ents(arms_s)
def H(e): return int(hashlib.sha256((SEED + "|" + ent_min[e]).encode()).hexdigest()[:8], 16) / 2**32
byfam = defaultdict(list)
for e in ent_arms: byfam[sorted(ent_fam[e])[0]].append(e)
CYC = ["D", "V", "D", "V", "R"]
assign = {}
for fam, es in byfam.items():
    es.sort(key=H)
    if len(es) == 1:
        assign[es[0]] = "D" if int(hashlib.sha256((SEED + "|fam|" + fam).encode()).hexdigest()[:8], 16) % 2 == 0 else "V"
    else:
        for i_, e in enumerate(es): assign[e] = CYC[i_ % 5]
ebytes_v1 = _bytes(ent_arms)
used = {"D": 0.0}
old_disc = set()
for e in sorted(ent_arms, key=H):
    if assign[e] == "D" and used["D"] + ebytes_v1[e] <= CAP_DISC:
        used["D"] += ebytes_v1[e]; old_disc.add(e)
v1_counts = {"strict_contrasts": len(arms_s), "strict_families": len({FAM[a["species"]] for a in arms_s}),
             "strict_species": len({a["species"] for a in arms_s})}
removed = sorted({a["species"] for a in arms_s if a["species"] in INELIG})

# (2) apply the eligibility rule
arms_s = [a for a in arms_s if a["species"] not in INELIG]
arms_l = [a for a in arms_l if a["species"] not in INELIG]
ent_arms, ent_min, ent_fam = _ents(arms_s)
ebytes = _bytes(ent_arms)
disc = {e for e in old_disc if e in ent_arms}
pool = [e for e in ent_arms if e not in disc]
pfam = lambda e: sorted(ent_fam[e])[0]

# (3) redraw validation / reserve only from entities outside discovery (never downloaded)
sel = {e: "discovery" for e in disc}
CAPV = CAP_VAL
usedV = 0.0
famcount = defaultdict(int)
for e in pool: famcount[pfam(e)] += 1
# pass 1: family coverage, families with fewest candidate entities first; lowest-hash entity that fits the cap
for fam in sorted(famcount, key=lambda f: (famcount[f], f)):
    for e in sorted([x for x in pool if pfam(x) == fam], key=H):
        if usedV + ebytes[e] <= CAPV:
            usedV += ebytes[e]; sel[e] = "validation"; break
# pass 2: remaining entities in hash order up to the cap (precision)
for e in sorted(pool, key=H):
    if e not in sel and usedV + ebytes[e] <= CAPV:
        usedV += ebytes[e]; sel[e] = "validation"
# reserve: per family the lowest-hash remaining entity, byte cap
usedR = 0.0
for fam in sorted(famcount):
    for e in sorted([x for x in pool if pfam(x) == fam and x not in sel], key=H):
        if usedR + ebytes[e] <= CAP_RES:
            usedR += ebytes[e]; sel[e] = "reserve"; break
for e in pool:
    sel.setdefault(e, "not_selected_tractability")
ELIG_INFO = {"rule": "species enter a cohort only if a canonical features.tsv with young-eligible genes is expected from 03_age; "
                     "bryophyte families and 03_age-conditional species excluded until features exist",
             "excluded_species": sorted(INELIG), "removed_from_strict_set": removed, "v1_strict": v1_counts,
             "discovery_entities_kept_from_v1": len(disc), "caps_bytes": {"discovery": CAP_DISC, "validation": CAPV, "reserve": CAP_RES},
             "validation_redraw": "pass 1: one lowest-hash entity per family (families with fewest entities first) if it fits the byte cap; "
                                  "pass 2: remaining entities in hash order up to the cap; reserve: lowest-hash remaining entity per family up to cap"}

'''
tail = r'''
_p = json.load(open(out + "/cohort_plan.json"))
_p["eligibility"] = ELIG_INFO
_p["expected_contributing_families_per_cohort"] = {c: _p["cohorts"][c]["families"] for c in ["discovery", "validation", "reserve"]}
_p["expected_contributing_family_count"] = {c: len(_p["cohorts"][c]["families"]) for c in ["discovery", "validation", "reserve"]}
_p["registered_minimum_taxonomic_families_check"] = "validation count must be >= 6 (value in protocol unchanged)"
_p["nonprimary_replication_strata"] = "Marchantiaceae, Funariaceae: declared non-primary, outside all primary cohorts in this version"
_p["unrepairable_note"] = _p["unrepairable_note"]
json.dump(_p, open(out + "/cohort_plan.json", "w"), indent=1)
print(json.dumps(_p["expected_contributing_family_count"]), file=sys.stderr)
'''
code = src[:i] + NEW + src[j:] + tail
exec(compile(code, "qualify_v2_composed", "exec"), {"__name__": "__main__"})
