#!/usr/bin/env python3
"""Post-freeze EXPLORATORY analyses added in revision (not registered; never replace the primary).

R1  Relative scale: matched observed/expected ratio (O/E) of induced young genes per contrast,
    O = induced matched young genes, E = sum over cells of n_young * ancient induction rate.
    log((O+0.5)/(E+0.5)); same hierarchy as the primary (contrast -> cluster -> species -> family),
    mean of family means with a Student t interval (df = families - 1).
R2  Precision-weighted random-effects (DerSimonian-Laird) summaries of family-level RD and log O/E,
    with binomial sampling variances propagated through the hierarchy (contrasts treated as
    independent, which understates variance where contrasts share controls).
R3  Age-resolution strata: families whose focal species has >=1 annotated panel relative within
    70 Ma versus families where the young class is effectively species-specific (no relative <=70 Ma).
R4  Attenuation sensitivity: observed interval divided by a range of attenuation factors.

Usage: python exploratory_revision.py --features F --effects E --contract C --outdir DIR
Matching cells and gates reproduce independent_primary.py exactly; the script checks that the
primary RD per contrast equals release/contrast_estimates.tsv when --check is given.
"""
import argparse
import json
import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

# Panel relatives within 70 Ma per focal species (age_evidence.json panel x age_tree.py node ages).
RELATIVES_LE70 = {
    "Beta_vulgaris": "Chenopodium quinoa, Spinacia oleracea (30 Ma)",
    "Brassica_napus": "Brassica rapa (0.1), Arabidopsis thaliana, A. lyrata, Capsella rubella (24), Carica papaya (70)",
    "Citrus_sinensis": "none",
    "Glycine_max": "Phaseolus vulgaris, Vigna unguiculata (19), Lotus japonicus, Medicago truncatula (54)",
    "Helianthus_annuus": "Lactuca sativa (35)",
    "Musa_acuminata": "none",
    "Populus_trichocarpa": "Manihot esculenta, Ricinus communis (70)",
    "Vitis_vinifera": "none",
    "Zea_mays": "Sorghum bicolor (12), Setaria italica (25), Brachypodium distachyon, Oryza sativa, O. brachyantha (55)",
    "Malus_domestica": "Prunus persica (50), Fragaria vesca (70)",
}
FIRST_NODE_GT70 = {"Beta_vulgaris": 115, "Brassica_napus": 100, "Citrus_sinensis": 97, "Glycine_max": 100,
                   "Helianthus_annuus": 90, "Musa_acuminata": 105, "Populus_trichocarpa": 105,
                   "Vitis_vinifera": 117, "Zea_mays": 100, "Malus_domestica": 93}


def wmv(x, w):
    m = float(np.sum(x * w) / np.sum(w))
    return m, float(np.sum(w * (x - m) ** 2) / np.sum(w))


def one_contrast(df, c):
    cm = df["control_mean"].to_numpy(float)
    covs = {"control": np.log10(1.0 + cm), "length": np.log10(df["cds_length"].to_numpy(float)),
            "gc": df["gc"].to_numpy(float), "mappability": df["mappability"].to_numpy(float)}
    key = np.zeros(len(df), dtype=np.int64)
    for name in ("control", "length", "gc", "mappability"):
        cuts = np.asarray(c["matching_cuts"][name], float)
        b = np.clip(np.searchsorted(cuts, covs[name], side="right") - 1, 0, len(cuts) - 2)
        key = key * 1000 + b
    induced = ((df["log2fc"].to_numpy(float) >= c["induction_log2fc"])
               & (df["padj"].to_numpy(float) <= c["fdr"])).astype(float)
    young = (df["age_class"] == "young").to_numpy()
    anc = (df["age_class"] == "ancient").to_numpy()
    ky, kc = key[young], key[anc]
    cy, invy, nyc = np.unique(ky, return_inverse=True, return_counts=True)
    ca, inva, nac = np.unique(kc, return_inverse=True, return_counts=True)
    oy = np.bincount(invy, weights=induced[young], minlength=len(cy))
    oa = np.bincount(inva, weights=induced[anc], minlength=len(ca))
    common = np.intersect1d(cy, ca)
    if len(common) == 0:
        return None
    iy, ia = np.searchsorted(cy, common), np.searchsorted(ca, common)
    ny, na = nyc[iy].astype(float), nac[ia].astype(float)
    pa = oa[ia] / na
    N = ny.sum()
    O = oy[iy].sum()
    E = float((ny * pa).sum())
    rd = (O - E) / N
    py = O / N
    var_e = float((ny ** 2 * pa * (1 - pa) / na).sum())
    var_rd = py * (1 - py) / N + var_e / N ** 2
    log_oe = math.log((O + 0.5) / (E + 0.5))
    var_log_oe = 1.0 / (O + 0.5) + var_e / (E + 0.5) ** 2
    # balance gate (identical to the reference)
    w = dict(zip(common.tolist(), (ny / na).tolist()))
    in_y, in_a = np.isin(ky, common), np.isin(kc, common)
    wa = np.array([w[k] for k in kc[in_a].tolist()], float)
    smds = []
    for name in ("control", "length", "gc", "mappability"):
        ym, yv = wmv(covs[name][young][in_y], np.ones(int(in_y.sum())))
        am, av = wmv(covs[name][anc][in_a], wa)
        s = math.sqrt((yv + av) / 2.0)
        smds.append(abs(ym - am) / s if s > 0 else (0.0 if ym == am else math.inf))
    ok = N >= c["minimum_matched_young"] and N / young.sum() >= c["minimum_young_coverage"] and max(smds) <= c["maximum_smd"]
    return dict(ok=ok, rd=rd, var_rd=var_rd, O=O, E=E, N=N, log_oe=log_oe, var_log_oe=var_log_oe)


def hier(rows, val, var):
    """contrast -> cluster -> species -> family means; variance propagated assuming independence."""
    t = defaultdict(list)
    for r in rows:
        t[(r["family"], r["species"], r["cluster"])].append((r[val], r[var]))
    sp = defaultdict(list)
    for (f, s, cl), v in t.items():
        k = len(v)
        sp[(f, s)].append((np.mean([a for a, _ in v]), sum(b for _, b in v) / k ** 2))
    fam = defaultdict(list)
    for (f, s), v in sp.items():
        k = len(v)
        fam[f].append((np.mean([a for a, _ in v]), sum(b for _, b in v) / k ** 2))
    out = {}
    for f, v in fam.items():
        k = len(v)
        out[f] = (float(np.mean([a for a, _ in v])), sum(b for _, b in v) / k ** 2)
    return out


def t_interval(x):
    x = np.asarray(x, float)
    k = len(x)
    m = float(x.mean())
    if k < 2:
        return m, None, None, None
    se = float(x.std(ddof=1) / math.sqrt(k))
    q = stats.t.ppf(0.975, k - 1)
    p = float(2 * stats.t.sf(abs(m / se), k - 1)) if se > 0 else float("nan")
    return m, m - q * se, m + q * se, p


def dersimonian_laird(y, v):
    y, v = np.asarray(y, float), np.asarray(v, float)
    w = 1 / v
    mf = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - mf) ** 2))
    k = len(y)
    tau2 = max(0.0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
    wr = 1 / (v + tau2)
    m = float(np.sum(wr * y) / np.sum(wr))
    se = float(math.sqrt(1 / np.sum(wr)))
    i2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    # Hartung-Knapp-Sidik-Jonkman interval (t, df = k-1), recommended for few studies
    q_hk = float(np.sum(wr * (y - m) ** 2) / (k - 1))
    se_hk = math.sqrt(q_hk / np.sum(wr))
    tq = stats.t.ppf(0.975, k - 1)
    return dict(estimate=m, ci_low=m - tq * se_hk, ci_high=m + tq * se_hk, se_hksj=se_hk,
                se_dl=se, tau2=tau2, I2=i2, Q=Q, k=k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--effects", required=True)
    ap.add_argument("--contract", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--check", help="release/contrast_estimates.tsv to verify RD per contrast")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    c = json.load(open(a.contract))
    feats = pd.read_csv(a.features, sep="\t", usecols=["species", "gene_id", "age_class", "cds_length", "gc",
                                                       "mappability", "include_primary"], dtype={"gene_id": str})
    feats = feats[(feats.include_primary == 1) & feats.age_class.isin(["young", "ancient"])].drop(columns="include_primary")
    eff = pd.read_csv(a.effects, sep="\t", usecols=["species", "gene_id", "contrast_id", "experiment_cluster",
                                                     "taxonomic_family", "stress", "control_mean", "log2fc", "padj",
                                                     "eligible"], dtype={"gene_id": str})
    eff = eff[eff.eligible == 1]
    df = eff.merge(feats, on=["species", "gene_id"], how="inner", validate="many_to_one")

    rows = []
    for (sp, cid), g in df.groupby(["species", "contrast_id"], sort=True):
        r = one_contrast(g, c)
        if r is None:
            continue
        r.update(species=sp, contrast=cid, cluster=g.experiment_cluster.iloc[0],
                 family=g.taxonomic_family.iloc[0], stress=g.stress.iloc[0])
        rows.append(r)
    allc = pd.DataFrame(rows)
    allc.to_csv(os.path.join(a.outdir, "R_contrasts.tsv"), sep="\t", index=False)
    ok = [r for r in rows if r["ok"]]

    if a.check:
        ref = pd.read_csv(a.check, sep="\t").set_index("contrast_id")
        diffs = [abs(r["rd"] - ref.loc[r["contrast"], "induction_risk_difference"]) for r in rows]
        assert max(diffs) < 1e-9, max(diffs)
        assert set(r["contrast"] for r in ok) == set(ref.index[ref.status == "eligible"])

    res = {"note": "Post-freeze exploratory analyses added in revision; not registered; do not replace the primary."}
    fam_rd = hier(ok, "rd", "var_rd")
    fam_lr = hier(ok, "log_oe", "var_log_oe")
    fams = sorted(fam_rd)
    m, lo, hi, p = t_interval([fam_rd[f][0] for f in fams])
    res["primary_reproduced"] = dict(estimate=m, ci_low=lo, ci_high=hi, p=p, k=len(fams))
    m, lo, hi, p = t_interval([fam_lr[f][0] for f in fams])
    res["R1_log_OE_t"] = dict(log_estimate=m, ratio=math.exp(m), ratio_ci_low=math.exp(lo),
                              ratio_ci_high=math.exp(hi), p=p, k=len(fams))
    # sensitivity of R1 to the continuity correction and to dropping the zero-count family
    for cc in (0.1, 1.0):
        alt = [dict(r, lo2=math.log((r["O"] + cc) / (r["E"] + cc))) for r in ok]
        fm = hier(alt, "lo2", "var_log_oe")
        mm, l2, h2, pp = t_interval([fm[f][0] for f in fams])
        res[f"R1_cc_{cc}"] = dict(ratio=math.exp(mm), ratio_ci_low=math.exp(l2), ratio_ci_high=math.exp(h2), p=pp)
    no_zero = [f for f in fams if not any(r["O"] == 0 for r in ok if r["family"] == f)]
    mm, l2, h2, pp = t_interval([fam_lr[f][0] for f in no_zero])
    res["R1_without_zero_count_families"] = dict(dropped=sorted(set(fams) - set(no_zero)), ratio=math.exp(mm),
                                                 ratio_ci_low=math.exp(l2), ratio_ci_high=math.exp(h2), p=pp,
                                                 k=len(no_zero))
    res["R2_random_effects_RD"] = dersimonian_laird([fam_rd[f][0] for f in fams], [fam_rd[f][1] for f in fams])
    re_lr = dersimonian_laird([fam_lr[f][0] for f in fams], [fam_lr[f][1] for f in fams])
    re_lr.update(ratio=math.exp(re_lr["estimate"]), ratio_ci_low=math.exp(re_lr["ci_low"]),
                 ratio_ci_high=math.exp(re_lr["ci_high"]))
    res["R2_random_effects_log_OE"] = re_lr

    sp_of = {r["family"]: r["species"] for r in ok}
    with_rel = [f for f in fams if RELATIVES_LE70[sp_of[f]] != "none"]
    no_rel = [f for f in fams if RELATIVES_LE70[sp_of[f]] == "none"]
    for name, sub in (("with_relative_le70", with_rel), ("species_specific_only", no_rel)):
        mm, l2, h2, pp = t_interval([fam_rd[f][0] for f in sub])
        ml, ll, hl, pl = t_interval([fam_lr[f][0] for f in sub])
        res[f"R3_{name}"] = dict(families=sub, rd=mm, rd_ci_low=l2, rd_ci_high=h2,
                                 ratio=math.exp(ml), ratio_ci_low=math.exp(ll) if ll is not None else None,
                                 ratio_ci_high=math.exp(hl) if hl is not None else None, k=len(sub))
    lo0, hi0 = res["primary_reproduced"]["ci_low"], res["primary_reproduced"]["ci_high"]
    res["R4_attenuation"] = [dict(factor=f, true_ci_low=lo0 / f, true_ci_high=hi0 / f)
                             for f in (0.39, 0.44, 0.50, 0.58, 0.75, 1.0)]

    fam_tab = []
    for f in fams:
        rs = [r for r in ok if r["family"] == f]
        sp = sp_of[f]
        fam_tab.append(dict(family=f, species=sp, contrasts=len(rs), stresses=",".join(sorted({r["stress"] for r in rs})),
                            matched_young=int(sum(r["N"] for r in rs)), induced_young=int(sum(r["O"] for r in rs)),
                            expected_induced_young=round(sum(r["E"] for r in rs), 2),
                            rd=round(fam_rd[f][0], 4), se_rd=round(math.sqrt(fam_rd[f][1]), 4),
                            oe_ratio=round(math.exp(fam_lr[f][0]), 3), se_log_oe=round(math.sqrt(fam_lr[f][1]), 3),
                            panel_relatives_le70Ma=RELATIVES_LE70[sp], first_node_gt70Ma=FIRST_NODE_GT70[sp]))
    pd.DataFrame(fam_tab).to_csv(os.path.join(a.outdir, "R_family_table.tsv"), sep="\t", index=False)
    pd.DataFrame([dict(species=s, panel_relatives_le70Ma=v, first_node_gt70Ma=FIRST_NODE_GT70[s],
                       effective_young_window=("species-specific (no panel relative <=70 Ma)" if v == "none"
                                               else "no homologue beyond the deepest panel node <=70 Ma"))
                  for s, v in RELATIVES_LE70.items()]).to_csv(os.path.join(a.outdir, "R_age_resolution.tsv"),
                                                              sep="\t", index=False)
    json.dump(res, open(os.path.join(a.outdir, "R_summary.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
