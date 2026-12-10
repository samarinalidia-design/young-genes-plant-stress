#!/usr/bin/env python3
"""Calibration of the eligibility rules by simulation (review 5.2). Exploratory.

Truth: gene age has NO effect on induction once true baseline expression is fixed. Young genes differ from ancient
genes only in their (lower) true baseline expression, as in the data. Counts are negative binomial, three control and
three treated samples, DESeq2-like Wald test with the true dispersion (oracle), BH among eligible genes, induced =
log2FC >= 1 and BH <= 0.05. Rules: registered (>= 10 reads in >= 3 of the 6 samples) and control-sample
(>= 10 reads in >= 3 controls). Estimators: unmatched RD (all eligible young - all eligible ancient) and matched RD
(ancient genes reweighted within the contract cells of log10(1 + estimated control mean)).

Scenarios for the probability that a gene is truly induced, pi(mu), identical for both ages:
  flat       pi = 0.08 at every expression level;
  decreasing pi falls from 0.20 (mu = 1) to 0.04 (mu >= 1000), linear in log10 mu (resembles Fig. 4);
  null       pi = 0 (no induction at all; false-positive calibration).
True induced genes get log2FC ~ U(1.5, 5); others log2FC = 0. Since the truth has no age effect, any nonzero RD is
bias created by the rule and/or the estimator. 200 replicates per scenario.

Usage (repository root): python results/eligibility_controls/simulate_filters.py
"""
import json
import os

import numpy as np
from scipy import stats

rng = np.random.default_rng(20261210)
CUTS = np.asarray(json.load(open("results/protocol/frozen_inputs/contract.json"))["matching_cuts"]["control"])
N_A, N_Y, NREP, N = 15000, 1500, 200, 3


def disp(mu):
    return 0.04 + 0.6 / np.maximum(mu, 0.1)  # mean-dispersion trend typical of plant RNA-seq (DESeq2 fits)


def pi_of(mu, scen):
    if scen == "flat":
        return np.full_like(mu, 0.08)
    if scen == "null":
        return np.zeros_like(mu)
    x = np.clip(np.log10(np.maximum(mu, 1)), 0, 3) / 3
    return 0.20 - 0.16 * x


def nb(mu, a, size):
    r = 1.0 / a
    p = r / (r + mu)
    return rng.negative_binomial(r[:, None], p[:, None], size=(len(mu), size))


def bh(p):
    n = len(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def one(scen):
    lmu = np.r_[rng.normal(2.3, 0.85, N_A), rng.normal(1.2, 0.85, N_Y)]  # log10 true control mean
    young = np.r_[np.zeros(N_A, bool), np.ones(N_Y, bool)]
    mu_c = 10 ** lmu
    true_ind = rng.random(len(mu_c)) < pi_of(mu_c, scen)
    lfc = np.where(true_ind, rng.uniform(1.5, 5, len(mu_c)), 0.0)
    mu_t = mu_c * 2 ** lfc
    a = disp(mu_c)
    c, t = nb(mu_c, a, N), nb(mu_t, disp(mu_t), N)
    mc, mt = c.mean(1), t.mean(1)
    l2 = np.log2((mt + 0.5) / (mc + 0.5))
    se = np.sqrt((1 / np.maximum(mc, 0.5) + disp(np.maximum(mc, 0.5))) / N +
                 (1 / np.maximum(mt, 0.5) + disp(np.maximum(mt, 0.5))) / N) / np.log(2)
    p = 2 * stats.norm.sf(np.abs(l2 / se))
    out = {}
    rules = {"registered": (np.c_[c, t] >= 10).sum(1) >= 3, "controls": (c >= 10).sum(1) >= 3}
    for name, el in rules.items():
        padj = np.ones(len(p))
        padj[el] = bh(p[el])
        call = el & (l2 >= 1) & (padj <= 0.05)
        y, an = el & young, el & ~young
        rd_u = call[y].mean() - call[an].mean()
        cell = np.clip(np.searchsorted(CUTS, np.log10(1 + mc), side="right") - 1, 0, len(CUTS) - 2)
        num, den, wsum, nmat = 0.0, 0.0, 0.0, 0
        for k in np.unique(cell[y]):
            yk, ak = y & (cell == k), an & (cell == k)
            if ak.sum() == 0:
                continue
            num += call[yk].sum()
            den += yk.sum() * call[ak].mean()
            nmat += yk.sum()
        rd_m = (num - den) / nmat
        fdr = ((call & ~true_ind).sum() / max(1, call.sum()))
        out[name] = dict(rd_unmatched=rd_u, rd_matched=rd_m, fdr=fdr,
                         share_young_eligible=y.sum() / young.sum(), share_anc_eligible=an.sum() / (~young).sum(),
                         false_up_rate_young=(call & ~true_ind & young).sum() / max(1, (y & ~true_ind).sum()),
                         false_up_rate_anc=(call & ~true_ind & ~young).sum() / max(1, (an & ~true_ind).sum()))
    return out


res = {}
for scen in ("null", "flat", "decreasing"):
    reps = [one(scen) for _ in range(NREP)]
    res[scen] = {rule: {k: dict(mean=float(np.mean([r[rule][k] for r in reps])),
                                sd=float(np.std([r[rule][k] for r in reps], ddof=1)))
                        for k in reps[0][rule]} for rule in reps[0]}
os.makedirs("results/eligibility_controls/results/extras", exist_ok=True)
json.dump(res, open("results/eligibility_controls/results/extras/simulation.json", "w"), indent=1)
for scen, v in res.items():
    for rule, d in v.items():
        print(f"{scen:10s} {rule:10s} " + "  ".join(f"{k}={100 * x['mean']:+.2f}±{100 * x['sd']:.2f}"
                                                    for k, x in d.items()))
