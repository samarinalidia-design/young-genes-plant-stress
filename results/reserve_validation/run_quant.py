#!/usr/bin/env python3
"""Download (SRA) and quantify runs with a quant_one-style consumer, writing the same layout as the validation
cohort: OUT/<unit>/receipt.json and OUT/<unit>/files/quant/<unit>/gene_counts.tsv (+ qc files).

Run inside the scientific image with sra-tools (environment/Dockerfile.science-sra), repository mounted at /work:

  # reserve cohort, frozen consumer (identical processing to the validation cohort)
  python results/reserve_validation/run_quant.py --cohort reserve \
     --consumer results/protocol/frozen_inputs/scripts/quant_one.py \
     --index-plan results/reserve_validation/index_plan_reserve.json --index-dir /work/.salmon_index \
     --out results/derived/reserve
  # tximport check: three validation studies, consumer with bias correction that keeps quant.sf
  python results/reserve_validation/run_quant.py --cohort validation --studies CL_33e491b863,CL_3aa061eb42,CL_4fc7121b4d \
     --consumer results/reserve_validation/quant_one_tx.py \
     --index-plan results/protocol/frozen_inputs/index_plan.json --index-dir /work/.salmon_index \
     --out results/derived/tximport_check

Units already holding a receipt are skipped, so the script can be restarted. The SRA object is deleted after use.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--studies", default="", help="comma-separated experiment_cluster ids (optional filter)")
    ap.add_argument("--consumer", required=True)
    ap.add_argument("--index-plan", required=True)
    ap.add_argument("--index-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cohort-manifest", default="results/protocol/frozen_inputs/cohort_manifest.tsv")
    ap.add_argument("--layout-table", default="results/protocol/frozen_inputs/layout_table.tsv")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/work/.scratch"))
    a = ap.parse_args()
    keep = set(filter(None, a.studies.split(",")))
    rows = [r for r in csv.DictReader(open(a.cohort_manifest), delimiter="\t")
            if r["cohort"] == a.cohort and (not keep or r["experiment_cluster"] in keep)]
    if not rows:
        sys.exit("no runs selected")
    os.makedirs(a.tmp, exist_ok=True)
    failed = []
    for r in rows:
        u = r["run_accession"]
        d = os.path.join(a.out, u)
        if os.path.exists(os.path.join(d, "receipt.json")):
            continue
        q = os.path.join(d, "files", "quant", u)
        os.makedirs(q, exist_ok=True)
        sra_dir = os.path.join(a.tmp, "sra_" + u)
        p = subprocess.run(["prefetch", u, "-O", sra_dir, "--max-size", "100G"], capture_output=True, text=True)
        objs = [os.path.join(root, f) for root, _, fs in os.walk(sra_dir) for f in fs if f.endswith((".sra", ".sralite"))]
        if p.returncode != 0 or not objs:
            failed.append((u, "prefetch", p.stderr[-500:]))
            continue
        man = os.path.join(a.tmp, u + "_manifest.json")
        json.dump({"files": [objs[0]]}, open(man, "w"))
        p = subprocess.run([sys.executable, a.consumer, "--manifest", man, "--index-dir", a.index_dir, "--out", q,
                            "--unit", u, "--cohort-manifest", a.cohort_manifest, "--index-plan", a.index_plan,
                            "--layout-table", a.layout_table], capture_output=True, text=True)
        shutil.rmtree(sra_dir, ignore_errors=True)
        os.remove(man)
        if p.returncode != 0:
            failed.append((u, "quant", (p.stdout + p.stderr)[-800:]))
            continue
        json.dump({"unit": u, "cohort": a.cohort, "consumer": a.consumer, "species": r["species"],
                   "experiment_cluster": r["experiment_cluster"]}, open(os.path.join(d, "receipt.json"), "w"), indent=1)
        print("ok", u, flush=True)
    json.dump(failed, open(os.path.join(a.out, f"failures_{a.cohort}.json"), "w"), indent=1)
    print("failed:", len(failed))


if __name__ == "__main__":
    main()
