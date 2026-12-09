#!/usr/bin/env python3
"""Build layout_table.tsv (run<TAB>SINGLE|PAIRED) from archived SRA XML (ncbi_sra_xml objects) for the locked
validation runs and discovery test runs. Metadata only. Also lists locked runs lacking an entry."""
import csv, glob, json, os, sys
import xml.etree.ElementTree as ET

lay = {}
files = glob.glob("/work/incoming/*.xml") + glob.glob("/datasets/metadata/objects/*.xml")
seen = set()
for f in files:
    try:
        root = ET.parse(f).getroot()
    except ET.ParseError:
        continue
    for ep in root.iter("EXPERIMENT_PACKAGE"):
        ll = ep.find(".//LIBRARY_LAYOUT")
        kind = None
        if ll is not None:
            for ch in ll:
                kind = ch.tag.upper()
        for run in ep.iter("RUN"):
            acc = run.get("accession")
            if acc and kind in ("SINGLE", "PAIRED"):
                lay[acc] = kind
need = [r["run_accession"] for r in csv.DictReader(open("/work/cohort_manifest.tsv"), delimiter="\t")
        if r["cohort"] == "validation"]
test = ["SRR18095202", "SRR37670802", "SRR39029384", "DRR895162"]
missing = [r for r in need if r not in lay]
os.makedirs("/work/qc", exist_ok=True)
with open("/work/layout_table.tsv", "w") as o:
    for r in sorted(lay):
        o.write("%s\t%s\n" % (r, lay[r]))
json.dump({"n_xml_files": len(files), "n_layout_entries": len(lay), "n_validation_runs": len(need),
           "validation_missing": missing, "test_runs_found": {t: lay.get(t) for t in test},
           "counts": {k: sum(1 for v in lay.values() if v == k) for k in ("SINGLE", "PAIRED")}},
          open("/work/qc/layout_summary.json", "w"), indent=1)
print(len(lay), "missing", len(missing), file=sys.stderr)
