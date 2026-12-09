"""Parse the protocol_harvest index and its objects into literal tables.
Usage: parse_harvest.py --index <index.json> --outdir /work
Outputs: archive_catalog.tsv, search_audit.json, missing_fields.json
No eligibility decisions; only literal archive fields and accession cross-links.
"""
import argparse, csv, json, os, re, sys, collections
import xml.etree.ElementTree as ET

ap = argparse.ArgumentParser()
ap.add_argument("--index", default=None)
ap.add_argument("--outdir", default="/work")
a = ap.parse_args()

idx_path = a.index
if not idx_path:
    for m in json.load(open("/work/dataset_manifest.json")):
        if m.get("kind") == "protocol_harvest":
            idx_path = m["dataset_path"]
if not idx_path:
    cands = [os.path.join("/work/incoming", f) for f in os.listdir("/work/incoming")]
    idx_path = cands[0]
idx = json.load(open(idx_path))
print("index", idx_path, len(idx["queries"]), "queries; failed", len(idx.get("failed_requests", [])), file=sys.stderr)


def species_of(q):
    m = re.match(r'"([^"]+)"\[Organism\]', q)
    return m.group(1) if m else ""


ATTR_MAP = [
    ("tissue", r"tissue|organ|cell[_ ]?type|plant[_ ]?part|body[_ ]?part|source[_ ]?name"),
    ("age_stage", r"^age|dev.*stage|growth[_ ]?stage|stage|time[_ ]?point.*(day|age)|days after|dpg|das\b"),
    ("genotype", r"genotype|cultivar|ecotype|accession|strain|variety|line|mutant|background|ecotype"),
    ("treatment", r"treat|stress|condition|environment|exposure|stimulus|agent"),
    ("dose", r"dose|concentration|temperature|intensity"),
    ("duration", r"duration|time|hours|\bhpt\b|\bhrs?\b"),
    ("replicate", r"replicate|rep\b|biorep|techrep|batch"),
]
FIELDS = ["record_type", "query_indices", "query_species", "organism", "taxon_id", "study_accession", "bioproject",
          "geo_series", "geo_samples", "experiment", "sample", "biosample", "run", "layout", "platform",
          "instrument", "library_strategy", "library_source", "library_selection", "total_spots", "total_bases",
          "run_size_bytes", "title", "study_title", "center", "tissue", "age_stage", "genotype", "treatment",
          "dose", "duration", "replicate", "all_sample_attributes", "assembly_accession", "assembly_name",
          "assembly_level", "refseq_category", "n_samples", "gds_type", "taxon", "summary_literal", "extra_links"]

rows = {}  # key -> dict
audit = []
qinfo = {}


def key_add(key, rec, qi):
    if key in rows:
        rows[key]["_q"].add(qi)
        return
    rec["_q"] = {qi}
    rows[key] = rec


def txt(e):
    return (e.text or "").strip() if e is not None else ""


def parse_sra(path, qi, sp):
    n = 0
    for ev, el in ET.iterparse(path, events=("end",)):
        if el.tag != "EXPERIMENT_PACKAGE":
            continue
        n += 1
        exp = el.find("EXPERIMENT")
        exp_acc = exp.get("accession", "") if exp is not None else ""
        title = txt(exp.find("TITLE")) if exp is not None else ""
        sref = exp.find("STUDY_REF") if exp is not None else None
        study_acc = sref.get("accession", "") if sref is not None else ""
        bp = ""
        geo = []
        if sref is not None:
            for x in sref.iter("EXTERNAL_ID"):
                if x.get("namespace") == "BioProject":
                    bp = txt(x)
        st = el.find("STUDY")
        study_title = ""
        if st is not None:
            study_title = txt(st.find("DESCRIPTOR/STUDY_TITLE"))
            for x in st.iter("EXTERNAL_ID"):
                if x.get("namespace") == "BioProject" and not bp:
                    bp = txt(x)
                if x.get("namespace", "").upper() == "GEO":
                    geo.append(txt(x))
            for x in st.iter("XREF_LINK"):
                if txt(x.find("DB")).upper() == "GEO":
                    geo.append(txt(x.find("ID")))
        ld = exp.find("DESIGN/LIBRARY_DESCRIPTOR") if exp is not None else None
        strat = src = sel = layout = ""
        if ld is not None:
            strat = txt(ld.find("LIBRARY_STRATEGY")); src = txt(ld.find("LIBRARY_SOURCE")); sel = txt(ld.find("LIBRARY_SELECTION"))
            lay = ld.find("LIBRARY_LAYOUT")
            if lay is not None and len(lay):
                layout = lay[0].tag
        plat = inst = ""
        pe = exp.find("PLATFORM") if exp is not None else None
        if pe is not None and len(pe):
            plat = pe[0].tag
            inst = txt(pe[0].find("INSTRUMENT_MODEL"))
        smp = el.find("SAMPLE")
        samp = biosamp = org = taxid = ""
        attrs = collections.OrderedDict()
        gsm = []
        if smp is not None:
            samp = smp.get("accession", "")
            for x in smp.iter("EXTERNAL_ID"):
                ns = x.get("namespace", "")
                if ns == "BioSample":
                    biosamp = txt(x)
                elif ns.upper() == "GEO":
                    gsm.append(txt(x))
            org = txt(smp.find("SAMPLE_NAME/SCIENTIFIC_NAME"))
            taxid = txt(smp.find("SAMPLE_NAME/TAXON_ID"))
            for sa in smp.iter("SAMPLE_ATTRIBUTE"):
                attrs[txt(sa.find("TAG"))] = txt(sa.find("VALUE"))
        # literal separate fields: first matching tag(s), values kept verbatim
        sep = {}
        for fld, rx in ATTR_MAP:
            hits = [f"{k}={v}" for k, v in attrs.items() if re.search(rx, k, re.I)]
            sep[fld] = " | ".join(hits)
        center = ""
        sub = el.find("SUBMISSION")
        if sub is not None:
            center = sub.get("center_name", "") or sub.get("lab_name", "")
        if not center and exp is not None:
            center = exp.get("center_name", "")
        runs = el.findall("RUN_SET/RUN")
        if not runs:
            runs = [None]
        for r in runs:
            rec = dict(record_type="sra_run", query_species=sp, organism=org, taxon_id=taxid,
                       study_accession=study_acc, bioproject=bp, geo_series=";".join(dict.fromkeys(geo)),
                       geo_samples=";".join(dict.fromkeys(gsm)), experiment=exp_acc, sample=samp,
                       biosample=biosamp, run=(r.get("accession", "") if r is not None else ""),
                       layout=layout, platform=plat, instrument=inst, library_strategy=strat,
                       library_source=src, library_selection=sel,
                       total_spots=(r.get("total_spots", "") if r is not None else ""),
                       total_bases=(r.get("total_bases", "") if r is not None else ""),
                       run_size_bytes=(r.get("size", "") if r is not None else ""),
                       title=title, study_title=study_title, center=center,
                       all_sample_attributes=json.dumps(attrs, ensure_ascii=False), **sep)
            key_add(("sra", exp_acc, rec["run"]), rec, qi)
        el.clear()
    return n


def parse_summary(path, db, qi, sp):
    d = json.load(open(path))
    res = d.get("result", {})
    uids = res.get("uids", [k for k in res if k != "uids"])
    for u in uids:
        s = res[u]
        if db == "gds":
            links = s.get("extrelations", []) or []
            bp = ";".join(l.get("targetobject", "") for l in links if l.get("relationtype") == "BioProject")
            srp = ";".join(l.get("targetobject", "") for l in links if l.get("relationtype") == "SRA")
            other = ";".join(f'{l.get("relationtype")}:{l.get("targetobject")}' for l in links
                             if l.get("relationtype") not in ("BioProject", "SRA"))
            gsms = ";".join(x.get("accession", "") for x in (s.get("samples") or []))
            rec = dict(record_type="gds", query_species=sp, organism=s.get("taxon", ""), bioproject=s.get("bioproject", "") or bp,
                       study_accession=srp, geo_series=s.get("accession", ""), geo_samples=gsms, title=s.get("title", ""),
                       n_samples=str(s.get("n_samples", "")), gds_type=s.get("gdstype", ""), taxon=s.get("taxon", ""),
                       summary_literal=(s.get("summary", "") or "")[:600], extra_links=other,
                       platform=s.get("gpl", ""))
            key_add(("gds", s.get("accession", u)), rec, qi)
        elif db == "bioproject":
            rec = dict(record_type="bioproject", query_species=sp, organism=s.get("organism_name", "") or s.get("project_organism", ""),
                       bioproject=s.get("project_acc", ""), title=s.get("project_title", ""),
                       study_title=s.get("project_name", ""), center=s.get("submitter_organization", "") or s.get("organization", ""),
                       summary_literal=(s.get("project_description", "") or "")[:600],
                       taxon=str(s.get("taxid", "")), gds_type=s.get("project_data_type", ""), extra_links=s.get("project_objtype", ""))
            key_add(("bp", s.get("project_acc", u)), rec, qi)
        elif db == "assembly":
            syn = s.get("synonym", {}) or {}
            rec = dict(record_type="assembly", query_species=sp, organism=s.get("organism", "") or s.get("speciesname", ""),
                       taxon_id=str(s.get("taxid", "")), bioproject=(s.get("gb_bioprojects") or [{}])[0].get("bioprojectaccn", "") if s.get("gb_bioprojects") else "",
                       biosample=s.get("biosampleaccn", ""),
                       assembly_accession=s.get("assemblyaccession", ""), assembly_name=s.get("assemblyname", ""),
                       assembly_level=s.get("assemblystatus", ""), refseq_category=s.get("refseq_category", ""),
                       extra_links=f'genbank={syn.get("genbank","")};refseq={syn.get("refseq","")};annot={s.get("annotrpturl","")}',
                       title=s.get("submitterorganization", ""))
            key_add(("asm", s.get("assemblyaccession", u)), rec, qi)
    return len(uids)


for q in idx["queries"]:
    qi = q["query_index"]; db = q["db"]; sp = species_of(q["query"])
    qinfo[qi] = (db, sp)
    ids_in_pages = 0; page_err = []
    for p in q.get("pages", []):
        try:
            ids_in_pages += len(json.load(open(p))["esearchresult"]["idlist"])
        except Exception as e:
            page_err.append(f"{p}: {e}")
    resolved = 0; res_err = []
    for r in q.get("resolutions", []):
        try:
            if db == "sra":
                resolved += parse_sra(r, qi, sp)
            else:
                resolved += parse_summary(r, db, qi, sp)
        except Exception as e:
            res_err.append(f"{r}: {type(e).__name__} {e}")
    audit.append({"query_index": qi, "db": db, "species": sp, "query": q["query"], "count": q.get("count"),
                  "ids_retrieved": q.get("ids"), "ids_in_pages_checked": ids_in_pages,
                  "truncated_at_cap": q.get("truncated_at_cap"), "n_pages": len(q.get("pages", [])),
                  "n_resolution_objects": len(q.get("resolutions", [])), "records_resolved_parsed": resolved,
                  "not_retrievable": (q.get("count", 0) or 0) - (q.get("ids") or 0),
                  "parse_errors": page_err + res_err})

# cross-link GEO series for sra rows via BioProject / SRP from gds records
bp2gse = collections.defaultdict(set)
srp2gse = collections.defaultdict(set)
for k, r in rows.items():
    if r["record_type"] == "gds":
        for b in filter(None, r["bioproject"].split(";")):
            bp2gse[b].add(r["geo_series"])
        for s in filter(None, r["study_accession"].split(";")):
            srp2gse[s].add(r["geo_series"])
for k, r in rows.items():
    if r["record_type"] == "sra_run":
        g = set(filter(None, r["geo_series"].split(";")))
        g |= bp2gse.get(r["bioproject"], set()) | srp2gse.get(r["study_accession"], set())
        r["geo_series"] = ";".join(sorted(g))

out = os.path.join(a.outdir, "archive_catalog.tsv")
with open(out, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(FIELDS)
    for k in sorted(rows, key=lambda x: tuple(map(str, x))):
        r = rows[k]
        r["query_indices"] = ";".join(str(x) for x in sorted(r.pop("_q")))
        w.writerow([str(r.get(c, "")).replace("\t", " ").replace("\n", " ") for c in FIELDS])

# missing fields per record type
miss = {}
cnt = collections.Counter()
for r in rows.values():
    cnt[r["record_type"]] += 1
    for c in FIELDS[3:]:
        if not r.get(c):
            miss.setdefault(r["record_type"], collections.Counter())[c] += 1
mf = {"record_counts": dict(cnt),
      "missing_by_field": {t: {c: n for c, n in sorted(m.items())} for t, m in miss.items()},
      "note": "missing = empty in the archive record; nothing inferred. Attribute fields are regex-grouped literal tag=value pairs; all_sample_attributes keeps every tag."}
# reuse: runs/experiments with >1 study accession or GEO link
reuse = collections.defaultdict(set)
for r in rows.values():
    if r["record_type"] == "sra_run" and r["geo_series"]:
        reuse[r["study_accession"] or r["bioproject"]].add(r["geo_series"])
mf["sra_studies_with_geo_link"] = len(reuse)
mf["sra_studies_total"] = len({r["study_accession"] for r in rows.values() if r["record_type"] == "sra_run"})
mf["sra_runs_without_biosample"] = sum(1 for r in rows.values() if r["record_type"] == "sra_run" and not r["biosample"])
json.dump(mf, open(os.path.join(a.outdir, "missing_fields.json"), "w"), indent=1)

sa = {"protocol": idx.get("protocol"), "protocol_sha256": idx.get("protocol_sha256"),
      "record_cap_per_query": idx.get("record_cap_per_query"), "index_path": idx_path,
      "failed_requests": idx.get("failed_requests", []), "n_queries": len(audit),
      "n_truncated": sum(1 for x in audit if x["truncated_at_cap"]),
      "unique_records_by_type": dict(cnt), "queries": audit}
json.dump(sa, open(os.path.join(a.outdir, "search_audit.json"), "w"), indent=1)
print("rows", len(rows), dict(cnt), "truncated", sa["n_truncated"], file=sys.stderr)
errs = [x for x in audit if x["parse_errors"]]
print("queries with parse errors", len(errs), file=sys.stderr)
for x in errs[:5]:
    print(x["query_index"], x["parse_errors"][:2], file=sys.stderr)
