#!/usr/bin/env python3
"""Amendment D1-D3 (owner decision 2026-12-06): metadata-only, no expression data is read.
- adds Zea_mays to index_plan.json from the CDS FASTA that defines its features.tsv universe
  (RefSeq GCF_902167145.1 cds_from_genomic), choosing the gene-id rule by identifier coverage only;
- adds the resulting Zea contrast(s) to contract.proposed.json expected_contrasts (rule of derive_effects.py);
- writes qc/metadata_check.json: every species of validation_downloads.json has an index_plan entry, every
  validation cluster resolves to unique strata from metadata alone, expected contrasts == metadata contrasts."""
import collections, csv, gzip, importlib.util, json, os, re, sys

W = "/work"
spec = importlib.util.spec_from_file_location("de", W + "/derive_effects.py")
de = importlib.util.module_from_spec(spec)
spec.loader.exec_module(de)

man = json.load(open(W + "/dataset_manifest.json"))
ents = man if isinstance(man, list) else man.get("objects", man.get("entries", []))
fa = None
for e in ents:
    u = (e.get("request") or {}).get("url") or ""
    if "GCF_902167145.1" in u and u.endswith("cds_from_genomic.fna.gz") and os.path.exists(e.get("dataset_path", "")):
        fa, url = e["dataset_path"], u
if fa is None:
    fa = "/datasets/reference/objects/742abafa71304d67002aa748a7266688963c2bccbacc636dfc60bdac8fd239e3.gz"
    url = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/167/145/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_cds_from_genomic.fna.gz"

uni = collections.defaultdict(set)
with open(W + "/features.tsv") as fh:
    hdr = next(fh).rstrip("\n").split("\t")
    si, gi = hdr.index("species"), hdr.index("gene_id")
    for l in fh:
        c = l.rstrip("\n").split("\t")
        uni[c[si]].add(c[gi])
U = {re.sub(r"^gene[:_-]", "", g).lower() for g in uni["Zea_mays"]}

ids = collections.defaultdict(set)
with gzip.open(fa, "rt", errors="replace") as fh:
    for l in fh:
        if l[0] != ">":
            continue
        h = l[1:].strip()
        ids["transcript_strip_version"].add(re.sub(r"\.\d+$", "", h.split()[0]))
        for key, rx in (("gene_tag", r"gene:(\S+)"), ("locus_tag", r"\[locus_tag=([^\]]+)\]"), ("bracket_gene", r"\[gene=([^\]]+)\]")):
            m = re.search(rx, h)
            if m:
                ids[key].add(m.group(1))
best, tried = None, {}
for typ, s in ids.items():
    sn = {re.sub(r"^gene[:_-]", "", x).lower() for x in s}
    cov = len(sn & U) / max(1, len(U))
    prec = len(sn & U) / max(1, len(sn))
    tried[typ] = {"coverage": cov, "precision": prec, "n_ids": len(sn)}
    sc = min(cov, prec)
    if sc > 0.3 and (best is None or sc > best["score"]):
        best = {"fasta": fa, "url": url, "id_type": typ, "coverage": cov, "precision": prec, "score": sc}
plan = json.load(open(W + "/index_plan.json"))
if best:
    plan["Zea_mays"] = best
json.dump(plan, open(W + "/index_plan.json", "w"), indent=1)

# ---- expected contrasts from metadata alone ----
allrows = de.read_tsv(W + "/cohort_manifest.tsv")
cond = {r["run_accession"]: r["condition"] for r in de.read_tsv(W + "/sample_manifest.tsv")}
groups = collections.OrderedDict()
for r in allrows:
    sp = r["species"].replace(" ", "_")
    if r["cohort"] == "validation" and sp in uni:
        groups.setdefault((sp, r["experiment_cluster"]), []).append(r)
meta, unresolved, rules = [], [], {}
for (sp, cl), rs in groups.items():
    cp = de.cluster_plan(rs, cond)
    if cp is None:
        unresolved.append([sp, cl, "runs missing in sample manifest"])
        continue
    for stress, ctrl, treat in cp:
        ok, msg, tl, rule = de.resolve_strata(ctrl, treat)
        cid = "%s_%s" % (cl, stress)
        if ok and len(ctrl) >= 3 and len(treat) >= 3 and len({x["biological_unit"] for x in ctrl + treat}) == len(ctrl + treat):
            meta.append({"species": sp, "contrast_id": cid, "family": rs[0]["taxonomic_family"], "stress": stress,
                         "n_control": len(ctrl), "n_treated": len(treat), "rule": rule})
        else:
            unresolved.append([sp, cid, msg or "arm size / biological unit problem"])
c = json.load(open(W + "/contract.proposed.json"))
have = {(x["species"], x["contrast_id"]) for x in c["expected_contrasts"]}
for m in meta:
    if (m["species"], m["contrast_id"]) not in have:
        c["expected_contrasts"].append({"species": m["species"], "contrast_id": m["contrast_id"]})
c["notes"] = c["notes"] + (" Amendment 2026-12-06 (owner decision, metadata only): Zea_mays added to the index plan "
    "(same RefSeq CDS annotation that defines its features universe) and the single Zea contrast CL_2b20745e10_drought_or_osmotic "
    "added to expected_contrasts by the registered unannotated-control-time rule (single control group serves all treated "
    "samples of the stress in the cluster); no criterion changed; no validation expression accessed.")
json.dump(c, open(W + "/contract.proposed.json", "w"), indent=1)

dsp = set()
sp_of = {r["run_accession"]: r["species"].replace(" ", "_") for r in allrows}
for req in json.load(open(W + "/validation_downloads.json")):
    for u in req.get("units", []):
        dsp.add(sp_of[u["unit"]])
fam = {m["family"] for m in meta}
exp = {(x["species"], x["contrast_id"]) for x in c["expected_contrasts"]}
chk = {"zea_fasta": fa, "zea_id_rules_tried": tried, "zea_plan": None if not best else {k: v for k, v in best.items() if k != "fasta"},
       "download_species": sorted(dsp), "species_without_index_plan": sorted(s for s in dsp if not plan.get(s)),
       "validation_clusters": len(groups), "unresolved_strata": unresolved,
       "metadata_contrasts": len(meta), "expected_contrasts": len(exp),
       "expected_minus_metadata": sorted(exp - {(m["species"], m["contrast_id"]) for m in meta}),
       "metadata_minus_expected": sorted({(m["species"], m["contrast_id"]) for m in meta} - exp),
       "families": sorted(fam), "n_families": len(fam),
       "rules": collections.Counter(m["rule"] for m in meta),
       "zea_contrasts": [m for m in meta if m["species"] == "Zea_mays"]}
os.makedirs(W + "/qc", exist_ok=True)
json.dump(chk, open(W + "/qc/metadata_check.json", "w"), indent=1)
print(json.dumps({k: chk[k] for k in ("species_without_index_plan", "unresolved_strata", "n_families", "zea_plan")}), file=sys.stderr)
