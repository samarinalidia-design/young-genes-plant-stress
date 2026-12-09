#!/usr/bin/env python3
"""Rewrite validation_downloads.json so each unit uses the NCBI SRA open-data mirror object when the archived
SRA XML lists one (size from the XML); otherwise keep the ENA FASTQ entry. Metadata only; idempotent.
  build_sra_downloads.py --incoming /work/incoming --out /work/validation_downloads.json"""
import argparse, glob, json, os, shutil
import xml.etree.ElementTree as ET

ap = argparse.ArgumentParser()
ap.add_argument("--incoming", default="/work/incoming")
ap.add_argument("--out", default="/work/validation_downloads.json")
ap.add_argument("--summary", default="/work/qc/sra_mirror_summary.json")
a = ap.parse_args()
base = "/work/qc/validation_downloads.ena.json"
if not os.path.exists(base):
    shutil.copy(a.out, base)
old = json.load(open(base))
mirror = {}
for f in glob.glob(os.path.join(a.incoming, "*.xml")):
    try:
        root = ET.parse(f).getroot()
    except ET.ParseError:
        continue
    for run in root.iter("RUN"):
        acc = run.get("accession")
        for sf in run.iter("SRAFile"):
            for alt in sf.iter("Alternatives"):
                u = alt.get("url", "")
                if "sra-pub-run-odp.s3.amazonaws.com" in u:
                    mirror[acc] = (u, int(sf.get("size")))
out, n_m, n_e, miss = [], 0, 0, []
for ent in old:
    if ent.get("kind") != "stream_quant":
        out.append(ent)
        continue
    ent = json.loads(json.dumps(ent))
    for u in ent["units"]:
        run = u["unit"]
        d0 = u["downloads"][0]
        if run in mirror:
            url, size = mirror[run]
            u["downloads"] = [{"kind": "download", "url": url, "asset_type": "rna_fastq",
                               "source_study_id": d0["source_study_id"], "expected_bytes": size,
                               "reason": "technical_failure",
                               "selection_rationale": "Locked validation run; NCBI SRA open-data mirror object (vdb-validate internal checksums), processed once by the frozen consumer."}]
            n_m += 1
        else:
            n_e += 1
            miss.append(run)
    ent["selection_rationale"] = ("Locked validation runs without a published raw-count matrix with verified crosswalk; "
                                  "reads processed one run at a time (SRA mirror object where listed, else ENA FASTQ with MD5).")
    out.append(ent)
json.dump(out, open(a.out, "w"), indent=1)
os.makedirs(os.path.dirname(a.summary), exist_ok=True)
json.dump({"units_mirror": n_m, "units_ena_fallback": n_e, "fallback_runs": miss,
           "mirror_bytes_total": sum(v[1] for v in mirror.values())}, open(a.summary, "w"), indent=1)
print(n_m, n_e)
