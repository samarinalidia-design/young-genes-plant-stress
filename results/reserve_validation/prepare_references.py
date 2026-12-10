#!/usr/bin/env python3
"""Download the RefSeq CDS references of the reserve species that the frozen index plan lacks and write
index_plan_reserve.json (frozen entries kept unchanged, new entries added).

The assemblies are those of the age pipeline (results/tasks/03_age/v7/age_evidence.json); the gene-id rule is
'bracket_gene' ([gene=...] in the FASTA header), as for every validation species, which yields the LOC... / symbol
identifiers of features.tsv. Needs network access.

Usage: python prepare_references.py --objects /datasets/reference/objects --out index_plan_reserve.json
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import tempfile
import urllib.request

NEW = {"Oryza_sativa": "GCF_034140825.1", "Medicago_truncatula": "GCF_003473485.1",
       "Solanum_lycopersicum": "GCF_036512215.1"}
FROZEN = "results/protocol/frozen_inputs/index_plan.json"


def resolve(acc):
    num = acc.split("_")[1].split(".")[0]
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{num[:3]}/{num[3:6]}/{num[6:9]}/"
    html = urllib.request.urlopen(base, timeout=60).read().decode()
    dirs = sorted(set(re.findall(rf'href="({re.escape(acc)}_[^"/]+)/"', html)))
    if len(dirs) != 1:
        raise SystemExit(f"{acc}: expected one assembly directory, found {dirs}")
    d = dirs[0]
    return f"{base}{d}/{d}_cds_from_genomic.fna.gz"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--objects", required=True)
    ap.add_argument("--out", default="results/reserve_validation/index_plan_reserve.json")
    a = ap.parse_args()
    os.makedirs(a.objects, exist_ok=True)
    plan = json.load(open(FROZEN))
    for sp, acc in NEW.items():
        url = resolve(acc)
        with tempfile.NamedTemporaryFile(delete=False, dir=a.objects) as tmp:
            with urllib.request.urlopen(url, timeout=600) as r:
                shutil.copyfileobj(r, tmp)
        h = hashlib.sha256(open(tmp.name, "rb").read()).hexdigest()
        dest = os.path.join(a.objects, h + ".gz")
        os.replace(tmp.name, dest)
        plan[sp] = {"fasta": dest, "url": url, "id_type": "bracket_gene", "assembly": acc,
                    "added": "reserve validation (PLAN.md section 3)"}
        print(sp, url, h)
    json.dump(plan, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
