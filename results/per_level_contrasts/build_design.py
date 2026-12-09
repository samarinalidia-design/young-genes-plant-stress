#!/usr/bin/env python3
"""Per-level contrast design: treatment level (time, dose, genotype) of every validation run, which the protocol
sample manifest left blank, from the public sample records (EBI BioSamples / NCBI BioSample JSON or XML and the
GEO series GSE253283 sample titles).

Usage: build_design.py --samples sample_manifest.tsv --cohort cohort_manifest.tsv --biosamples DIR --out-attr
       sample_attributes.tsv --out-design design_corrected.tsv

DIR holds <biosample>.json files (EBI BioSamples), ncbi_missing.xml (NCBI efetch, db=biosample) and
GSE253283_gsm.txt (GEO, targ=gsm, form=text). The attribute text used for each run is written to
sample_attributes.tsv so the design can be audited without refetching.

design_corrected.tsv: one row per run with arm (control/treated), stratum (time, dose or genotype level) and
control_stratum (the stratum label of the control group it is compared with). A contrast is one treated stratum
against its control stratum within the original experiment cluster.
"""
import argparse
import json
import os
import re
import xml.etree.ElementTree as ET

import pandas as pd


def load_attrs(d):
    out = {}
    for f in os.listdir(d):
        if f.endswith(".json"):
            j = json.load(open(os.path.join(d, f), encoding="utf-8"))
            a = {k: "; ".join(x["text"] for x in v) for k, v in j.get("characteristics", {}).items()}
            a["_name"] = j.get("name", "")
            out[f[:-5]] = a
    x = os.path.join(d, "ncbi_missing.xml")
    if os.path.exists(x):
        for b in ET.parse(x).getroot().findall("BioSample"):
            a = {e.get("attribute_name"): e.text for e in b.iter("Attribute")}
            t = b.find(".//Title")
            a["_name"] = t.text if t is not None else ""
            out[b.get("accession")] = a
    geo = {}
    g = os.path.join(d, "GSE253283_gsm.txt")
    if os.path.exists(g):
        cur = None
        for l in open(g, encoding="utf-8"):
            if l.startswith("^SAMPLE"):
                cur = l.split("=")[1].strip()
            elif l.startswith("!Sample_title") and cur:
                geo[cur] = l.split("=", 1)[1].strip()
    return out, geo


def label(species, a, geo):
    """Return (source_text, stratum) for one sample; stratum None = arm-level label is enough."""
    name = a.get("_name", "") or ""
    trt = a.get("treatment", "") or ""
    if species == "Populus trichocarpa":
        m = re.search(r"(short-term|prolonged|control-untreated)", name)
        return name, {"short-term": "short_term", "prolonged": "prolonged", "control-untreated": "untreated"}[m.group(1)]
    if species == "Helianthus annuus":
        m = re.search(r"for (\d+) hours", trt)
        return trt, (m.group(1) + "h") if m else "untreated"
    if species == "Brassica napus":
        m = re.search(r"(\d+)h", trt)
        return trt, (m.group(1) + "h") if m else "untreated"
    if species == "Vitis vinifera":
        return trt, {"Low salinity": "low_NaCl", "High salinity": "high_NaCl"}.get(trt, "untreated")
    if species == "Zea mays":
        if trt.startswith("moderate"):
            return trt, "moderate_10d"
        if trt.startswith("Severe"):
            return trt, "severe_13d"
        return trt, "untreated"
    if species == "Citrus sinensis":
        title = geo.get(name, "")
        m = re.search(r"(\d+) days after storage", title)
        return f"{name}: {title}", f"storage_{m.group(1)}d"
    if species == "Glycine max":
        sn = a.get("sample_name", "")
        return sn, ("GmACO9_OE" if ("GmACO9" in sn and "DN50" not in sn) else "DN50_WT")
    return trt or name, "single"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--biosamples", required=True)
    ap.add_argument("--out-attr", required=True)
    ap.add_argument("--out-design", required=True)
    a = ap.parse_args()
    s = pd.read_csv(a.samples, sep="\t", dtype=str)
    c = pd.read_csv(a.cohort, sep="\t", dtype=str)
    v = s[s.run_accession.isin(set(c[c.cohort == "validation"].run_accession))].copy()
    fam = dict(zip(c.run_accession, c.taxonomic_family))
    attrs, geo = load_attrs(a.biosamples)
    rows = []
    for _, r in v.iterrows():
        src, st = label(r.species, attrs[r.biological_unit], geo)
        arm = "control" if r.condition == "control" else "treated"
        rows.append(dict(run_accession=r.run_accession, biological_unit=r.biological_unit, species=r.species,
                         study_id=r.study_id, experiment_cluster=r.experiment_cluster,
                         taxonomic_family=fam[r.run_accession], condition=r.condition, arm=arm, stratum=st,
                         tissue=r.tissue, genotype=r.genotype, source_text=src))
    d = pd.DataFrame(rows)
    # control stratum: time-matched control where the design has one per level (Citrus storage day, Glycine
    # genotype); otherwise the single untreated control group of the cluster.
    def ctrl_stratum(r):
        if r.arm == "control":
            return r.stratum
        if r.species in ("Citrus sinensis", "Glycine max"):
            return r.stratum
        cs = set(d[(d.experiment_cluster == r.experiment_cluster) & (d.arm == "control")].stratum)
        assert len(cs) == 1, (r.experiment_cluster, cs)
        return cs.pop()
    d["control_stratum"] = d.apply(ctrl_stratum, axis=1)
    d[["run_accession", "biological_unit", "species", "source_text"]].to_csv(a.out_attr, sep="\t", index=False)
    d.drop(columns=["source_text"]).to_csv(a.out_design, sep="\t", index=False)
    summ = d.groupby(["species", "experiment_cluster", "condition", "stratum", "control_stratum"]).size()
    print(summ.to_string())


if __name__ == "__main__":
    main()
