#!/usr/bin/env python3
"""Network-free derivation of the effect table (S07, AGENT_INTERFACE section 6).

  derive_effects.py --group discovery|validation --manifest /work/dataset_manifest.json
      --features /work/features.tsv --samples /work/sample_manifest.tsv --out /work/effects.tsv
      [--cohort-manifest /work/cohort_manifest.tsv] [--contract /work/contract.json]
      [--index-plan /work/index_plan.json] [--downloads /work/validation_downloads.json]

Inputs are located ONLY through the dataset manifest: entries of kind 'stream_quant' in the storage group
of --group, keyed by their unit (= run accession), never by object name. Run list, control/treated roles
and taxonomic family come from the frozen cohort manifest (rows with cohort == group) and the frozen
sample manifest. Raw 'expression_matrix' / 'raw_counts' objects selected by request.source_study_id and
request.asset_type are used for a study when no stream_quant unit exists for its runs.

Per (species, experiment cluster): per-run gene counts -> crosswalk to the features universe (best of
identity / strip 'gene:' prefix / strip version / lower-case) -> integer counts over the FULL universe
(genes without a transcript are 0 and become eligible=0 under the >=10 counts in >=3 samples rule) ->
reference effects_from_counts.R (DESeq2, unchanged copy). No random numbers. Blocks sorted by
(species, contrast_id), genes sorted by gene_id.

Stratum rule (registered, metadata only; amendment D3 of 2026-12-06): tissue and genotype must be a single
value over control+treated samples of a contrast. time_hours: (a) if all controls of the cluster have an
unannotated (blank) time, the single control group serves as control for ALL treated samples of that stress
in the cluster, whatever their annotated times, giving ONE contrast per stress; the DESeq2 sample table
then carries the constant time label 'pooled_unannotated_control_time'; this requires exactly one
control_group among the controls. (b) otherwise time_hours must be a single value over all samples (as
before); a contrast that violates it is rejected, never split or substituted.
A preflight checks, from metadata alone, that every species of validation_downloads.json has an
index_plan.json entry and that every cluster of the cohort resolves to unique strata.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import re
import subprocess
import sys

HEADER = ("species gene_id contrast_id study_id experiment_cluster taxonomic_family stress control_mean "
          "log2fc lfc_se padj eligible").split()
HERE = os.path.dirname(os.path.abspath(__file__))
POOLED = "pooled_unannotated_control_time"


def log(*a):
    print(*a, file=sys.stderr)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def entries(manifest_path):
    m = json.load(open(manifest_path))
    if isinstance(m, dict):
        m = m.get("objects", m.get("entries", []))
    return m


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def find_units(ents, group):
    out = {}
    for e in ents:
        if e.get("kind") != "stream_quant" or not e.get("unit"):
            continue
        if e.get("storage_group") not in (None, group):
            continue
        stamp = e.get("derived_utc", "")
        if e["unit"] not in out or stamp > out[e["unit"]][1]:
            out[e["unit"]] = (e["dataset_path"], stamp)
    return {k: v[0] for k, v in out.items()}


def unit_file(derived, unit, name):
    p = derived.get(unit)
    if not p:
        return None
    for c in (p + "/files/quant/%s/%s" % (unit, name), p + "/quant/%s/%s" % (unit, name)):
        if os.path.exists(c):
            return c
    return None


def find_matrices(ents, group, study):
    res = []
    for e in ents:
        r = e.get("request") or {}
        if r.get("source_study_id") == study and r.get("asset_type") in ("expression_matrix", "raw_counts") \
                and e.get("storage_group") in (None, group) and e.get("dataset_path") and os.path.exists(e["dataset_path"]):
            res.append(e["dataset_path"])
    return sorted(res)


def variants(g):
    return {"identity": g, "strip_gene_prefix": re.sub(r"^gene[:_-]", "", g),
            "strip_version": re.sub(r"\.\d+$", "", g), "lower": g.lower()}


def best_crosswalk(ids, universe):
    low = {x.lower(): x for x in universe}
    best = None
    for name in ("identity", "strip_gene_prefix", "strip_version", "lower"):
        mp = {}
        for g in ids:
            v = variants(g)[name]
            u = low.get(v) if name == "lower" else (v if v in universe else None)
            if u is not None:
                mp[g] = u
        if best is None or len(mp) > len(best[2]):
            best = (name, len(mp), mp)
    return best


def read_counts_file(path):
    d = {}
    with open(path) as fh:
        next(fh)
        for l in fh:
            g, n, _ = l.rstrip("\n").split("\t")
            d[g] = float(n)
    return d


def resolve_strata(ctrl, treat):
    """Metadata-only stratum resolution. Returns (ok, message, time_label, rule)."""
    samples = ctrl + treat
    for k in ("tissue", "genotype"):
        v = {x[k] for x in samples}
        if len(v) != 1:
            return False, "stratum %s not unique %s" % (k, sorted(v)), None, None
    ct = {x["time_hours"].strip() for x in ctrl}
    tt = {x["time_hours"].strip() for x in treat}
    if ct == {""} and tt != {""}:
        if len({x["control_group"] for x in ctrl}) != 1:
            return False, "unannotated control time but several control groups", None, None
        return True, "", POOLED, "pooled_unannotated_control_time"
    allt = ct | tt
    if len(allt) != 1:
        return False, "stratum time_hours not unique %s" % sorted(allt), None, None
    return True, "", sorted(allt)[0], "single_time"


def cluster_plan(rs, cond):
    """contrasts of one (species, cluster): list of (stress, ctrl, treat) from metadata."""
    roles = {x["run_accession"]: cond.get(x["run_accession"]) for x in rs}
    if any(v is None for v in roles.values()):
        return None
    ctrl = [x for x in rs if roles[x["run_accession"]] == "control"]
    out = []
    for stress in sorted({v for v in roles.values() if v != "control"}):
        out.append((stress, ctrl, [x for x in rs if roles[x["run_accession"]] == stress]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=["discovery", "validation"])
    ap.add_argument("--manifest", default="/work/dataset_manifest.json")
    ap.add_argument("--features", default="/work/features.tsv")
    ap.add_argument("--samples", default="/work/sample_manifest.tsv")
    ap.add_argument("--cohort-manifest", default="/work/cohort_manifest.tsv")
    ap.add_argument("--contract", default="/work/contract.json")
    ap.add_argument("--index-plan", default="/work/index_plan.json")
    ap.add_argument("--downloads", default="/work/validation_downloads.json")
    ap.add_argument("--rscript", default=os.path.join(HERE, "effects_from_counts.R"))
    ap.add_argument("--workdir", default="/work/.scratch/derive_%s")
    ap.add_argument("--out", required=True)
    ap.add_argument("--audit", default=None)
    a = ap.parse_args()
    wd = a.workdir % a.group if "%s" in a.workdir else a.workdir
    os.makedirs(wd, exist_ok=True)
    audit_path = a.audit or os.path.splitext(a.out)[0] + "_derivation_audit.json"

    universe = collections.defaultdict(set)
    with open(a.features, newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        si, gi = hdr.index("species"), hdr.index("gene_id")
        for r in rd:
            universe[r[si]].add(r[gi])
    allrows = read_tsv(a.cohort_manifest)
    cohort = [r for r in allrows if r["cohort"] == a.group]
    cond = {r["run_accession"]: r["condition"] for r in read_tsv(a.samples)}
    ents = entries(a.manifest)
    derived = find_units(ents, a.group)
    audit = {"group": a.group, "features_sha256": sha256(a.features), "n_cohort_runs": len(cohort),
             "n_stream_quant_units_visible": len(derived), "contrasts": {}, "problems": [], "unprocessable_runs": [],
             "crosswalk": {}, "rscript_sha256": sha256(a.rscript), "preflight": {}}

    # ---- preflight from metadata alone ----
    pf = audit["preflight"]
    if os.path.exists(a.downloads) and os.path.exists(a.index_plan):
        plan = json.load(open(a.index_plan))
        sp_of = {r["run_accession"]: r["species"].replace(" ", "_") for r in allrows}
        dsp = set()
        for req in json.load(open(a.downloads)):
            for u in req.get("units", []):
                if u["unit"] in sp_of:
                    dsp.add(sp_of[u["unit"]])
                else:
                    pf.setdefault("units_not_in_cohort_manifest", []).append(u["unit"])
        pf["download_species"] = sorted(dsp)
        pf["species_without_index_plan"] = sorted(s for s in dsp if not plan.get(s))
        pf["species_without_universe"] = sorted(s for s in dsp if s not in universe)
    pf["unresolved_strata"] = []
    vgroups = collections.OrderedDict()
    for r in allrows:
        if r["cohort"] == "validation" and r["species"].replace(" ", "_") in universe:
            vgroups.setdefault((r["species"].replace(" ", "_"), r["experiment_cluster"]), []).append(r)
    pf["validation_clusters"] = len(vgroups)
    pf["rules_applied"] = {}
    for (sp, cl), rs in vgroups.items():
        cp = cluster_plan(rs, cond)
        if cp is None:
            pf["unresolved_strata"].append([sp, cl, "runs missing in sample manifest"])
            continue
        for stress, ctrl, treat in cp:
            ok, msg, _, rule = resolve_strata(ctrl, treat)
            if not ok:
                pf["unresolved_strata"].append([sp, "%s_%s" % (cl, stress), msg])
            else:
                pf["rules_applied"]["%s_%s" % (cl, stress)] = rule
    bad = pf.get("species_without_index_plan") or pf.get("units_not_in_cohort_manifest") or pf["unresolved_strata"]
    if bad and a.group == "validation":
        json.dump(audit, open(audit_path, "w"), indent=1)
        sys.exit("preflight failed: %s" % json.dumps(pf)[:600])

    groups = collections.OrderedDict()
    for r in cohort:
        sp = r["species"].replace(" ", "_")
        if sp not in universe:
            audit["unprocessable_runs"].append([r["run_accession"], sp, r["study_id"], "species has no universe in features.tsv"])
            continue
        groups.setdefault((sp, r["experiment_cluster"]), []).append(r)

    tables = []
    for (sp, cl), rs in groups.items():
        U = universe[sp]
        cp = cluster_plan(rs, cond)
        if cp is None:
            audit["problems"].append("%s/%s: runs missing in sample manifest" % (sp, cl))
            continue
        study, fam = rs[0]["study_id"], rs[0]["taxonomic_family"]
        for stress, ctrl, treat in cp:
            cid = "%s_%s" % (cl, stress)
            info = {"species": sp, "study": study, "n_control": len(ctrl), "n_treated": len(treat), "runs": {}}
            audit["contrasts"][cid] = info
            samples = ctrl + treat
            ids = [x["run_accession"] for x in samples]
            if len(ctrl) < 3 or len(treat) < 3:
                audit["problems"].append("%s: fewer than 3 units per arm" % cid)
                continue
            ok, msg, tlabel, rule = resolve_strata(ctrl, treat)
            if not ok:
                audit["problems"].append("%s: %s" % (cid, msg))
                continue
            info["stratum_rule"] = rule
            cts = {}
            missing = [i for i in ids if unit_file(derived, i, "gene_counts.tsv") is None]
            if not missing:
                for i in ids:
                    cts[i] = read_counts_file(unit_file(derived, i, "gene_counts.tsv"))
                    info["runs"][i] = {"counts_sha256": sha256(unit_file(derived, i, "gene_counts.tsv"))}
                    mi = unit_file(derived, i, "salmon_meta_info.json")
                    if mi:
                        info["runs"][i]["mapping_rate_pct"] = json.load(open(mi)).get("percent_mapped")
                info["source"] = "stream_quant"
            else:
                mats = find_matrices(ents, a.group, study)
                if not mats:
                    audit["problems"].append("%s: no stream_quant unit for %s and no matrix for study" % (cid, missing[:3]))
                    continue
                got = {}
                for mpath in mats:
                    with open(mpath) as fh:
                        h = next(fh).rstrip("\n").split("\t")
                        if not set(ids) <= set(h):
                            continue
                        col = {i: h.index(i) for i in ids}
                        for i in ids:
                            got[i] = {}
                        for l in fh:
                            c = l.rstrip("\n").split("\t")
                            for i in ids:
                                got[i][c[0]] = float(c[col[i]])
                    info["source"] = "matrix:" + mpath
                    break
                if not got:
                    audit["problems"].append("%s: matrix lacks the run columns" % cid)
                    continue
                cts = got
            names = set()
            for i in ids:
                names |= set(cts[i])
            method, n, mp = best_crosswalk(sorted(names), U)
            frac = n / max(1, len(names))
            audit["crosswalk"][cid] = {"method": method, "ids": len(names), "mapped": n, "fraction": frac}
            if frac < 0.9:
                audit["problems"].append("%s: identifiers do not map onto the universe (%.3f)" % (cid, frac))
                continue
            bu = [x["biological_unit"] for x in samples]
            if len(set(bu)) != len(bu):
                audit["problems"].append("%s: duplicated biological units" % cid)
                continue
            genes = sorted(U)
            agg = {}
            for i in ids:
                d = collections.defaultdict(float)
                for g, v in cts[i].items():
                    u = mp.get(g)
                    if u is not None:
                        d[u] += v
                agg[i] = d
            info["universe_genes"] = len(genes)
            info["universe_genes_without_transcript"] = sum(1 for g in genes if g not in agg[ids[0]])
            cpth = os.path.join(wd, cid + "_counts.tsv")
            with open(cpth, "w") as o:
                o.write("gene_id\t" + "\t".join(ids) + "\n")
                for g in genes:
                    o.write(g + "\t" + "\t".join(str(int(round(agg[i].get(g, 0.0)))) for i in ids) + "\n")
            sp_path = os.path.join(wd, cid + "_samples.tsv")
            cset = {x["run_accession"] for x in ctrl}
            with open(sp_path, "w") as o:
                o.write("sample_id\tbiological_unit\tcondition\tbatch\tspecies\ttissue\tgenotype\ttime_hours\n")
                for x in samples:
                    o.write("\t".join([x["run_accession"], x["biological_unit"],
                                       "control" if x["run_accession"] in cset else "treated", "b1", sp,
                                       x["tissue"], x["genotype"], tlabel]) + "\n")
            cj = os.path.join(wd, cid + "_contrast.json")
            json.dump({"control": "control", "treatment": "treated", "contrast_id": cid, "study_id": study,
                       "experiment_cluster": cl, "taxonomic_family": fam, "stress": stress}, open(cj, "w"))
            ep = os.path.join(wd, cid + "_effects.tsv")
            p = subprocess.run(["Rscript", a.rscript, cpth, sp_path, a.features, cj, ep], capture_output=True, text=True)
            if p.returncode != 0:
                audit["problems"].append("%s: DESeq2 failed: %s" % (cid, p.stderr[-400:]))
                continue
            rows = sum(1 for _ in open(ep)) - 1
            info["rows"] = rows
            tables.append((sp, cid, ep))
            os.remove(cpth)

    n = 0
    with open(a.out, "w", newline="") as o:
        o.write("\t".join(HEADER) + "\n")
        for sp, cid, ep in sorted(tables):
            for r in read_tsv(ep):
                o.write("\t".join(r[h] for h in HEADER) + "\n")
                n += 1
    audit["rows_written"] = n
    audit["contrasts_written"] = len(tables)
    audit["expected_rows"] = sum(len(universe[sp]) for sp, _, _ in tables)
    if os.path.exists(a.contract):
        exp = {(str(x["species"]), str(x["contrast_id"])) for x in json.load(open(a.contract)).get("expected_contrasts", [])}
        got = {(sp, cid) for sp, cid, _ in tables}
        if exp and a.group == "validation":
            audit["expected_contrasts_missing"] = sorted(exp - got)
            audit["unexpected_contrasts"] = sorted(got - exp)
    json.dump(audit, open(audit_path, "w"), indent=1)
    log(json.dumps({k: audit[k] for k in ("rows_written", "expected_rows", "contrasts_written", "problems")}))
    if audit["problems"] and a.group == "validation":
        sys.exit("derivation problems: %s" % audit["problems"][:3])
    if a.group == "validation" and (audit.get("expected_contrasts_missing") or audit.get("unexpected_contrasts")):
        sys.exit("contrasts differ from the contract: missing %s unexpected %s" % (
            audit.get("expected_contrasts_missing"), audit.get("unexpected_contrasts")))
    if n != audit["expected_rows"]:
        sys.exit("row count does not match the universe")


if __name__ == "__main__":
    main()
