#!/usr/bin/env python3
"""Auditor check (08b call 3): summarize the frozen consumer's outputs for test units and compare gene counts with
every earlier derived discovery quantification of the same run (dataset_path/files/<output>). Never fails."""
import argparse, json, os, math, hashlib
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--units", nargs="+")
ap.add_argument("--frozen", default="/inputs/08_protocol/scripts/quant_one.py")
a = ap.parse_args()
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
res = {"frozen_consumer_sha256": sha(a.frozen), "work_consumer_sha256": sha("/work/scripts/quant_one.py")}
res["byte_identical"] = res["frozen_consumer_sha256"] == res["work_consumer_sha256"]
dm = json.load(open("/work/dataset_manifest.json")) if os.path.exists("/work/dataset_manifest.json") else []
if isinstance(dm, dict): dm = dm.get("objects", dm.get("entries", []))
def counts(p):
    d = {}
    with open(p) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        gi, ni = h.index("gene_id"), h.index("num_reads")
        for l in fh:
            f = l.rstrip("\n").split("\t"); d[f[gi]] = float(f[ni])
    return d
def pearson(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    sxy = sum((i - mx) * (j - my) for i, j in zip(x, y)); sx = sum((i - mx) ** 2 for i in x); sy = sum((j - my) ** 2 for j in y)
    return sxy / math.sqrt(sx * sy) if sx and sy else None
for u in a.units:
    r = {}; base = "/work/quant/" + u
    for fn in ("layout.json", "salmon_meta_info.json"):
        p = os.path.join(base, fn)
        if os.path.exists(p):
            j = json.load(open(p)); j.pop("vdb_dump_head", None); r[fn] = j
    p = os.path.join(base, "vdb_validate.txt")
    if os.path.exists(p): r["vdb_validate_tail"] = open(p).read()[-300:]
    p = os.path.join(base, "fastp.json")
    if os.path.exists(p):
        j = json.load(open(p)); s = j.get("summary", {})
        r["fastp"] = {"command": j.get("command"), "before_reads": s.get("before_filtering", {}).get("total_reads"),
                      "after_reads": s.get("after_filtering", {}).get("total_reads"),
                      "read1_mean_length_before": s.get("before_filtering", {}).get("read1_mean_length"),
                      "adapter_trimmed_reads": j.get("adapter_cutting", {}).get("adapter_trimmed_reads")}
    gp = os.path.join(base, "gene_counts.tsv")
    new = counts(gp) if os.path.exists(gp) else None
    r["new_genes"] = len(new) if new else 0
    r["new_sum"] = sum(new.values()) if new else None
    cmp = []
    for o in dm:
        if o.get("kind") != "stream_quant" or o.get("unit") != u: continue
        key = "quant/%s/gene_counts.tsv" % u
        if key not in o.get("outputs", {}): continue
        op = os.path.join(o["dataset_path"], "files", key)
        c = {"script_sha256": o.get("script_sha256"), "derived_utc": o.get("derived_utc"), "exists": os.path.exists(op)}
        lp = os.path.join(o["dataset_path"], "files", "quant/%s/layout.json" % u)
        if os.path.exists(lp):
            try:
                lj = json.load(open(lp)); c["earlier_layout"] = {k: lj.get(k) for k in ("paired", "layout", "layout_source", "vdb_dump_layout", "sra_xml_layout") if k in lj}
            except Exception as e: c["earlier_layout_error"] = repr(e)[:120]
        if new and c["exists"]:
            try:
                old = counts(op); ks = sorted(set(old) & set(new))
                c.update({"old_genes": len(old), "shared_keys": len(ks), "sum_old": sum(old.values()),
                          "log1p_pearson": pearson([math.log1p(old[k]) for k in ks], [math.log1p(new[k]) for k in ks]) if ks else None})
            except Exception as e: c["compare_error"] = repr(e)[:200]
        cmp.append(c)
    r["earlier"] = cmp
    res[u] = r
json.dump(res, open(a.out, "w"), indent=1, default=str)
print("ok", {u: res[u].get("new_genes") for u in a.units}, file=os.sys.stderr)
