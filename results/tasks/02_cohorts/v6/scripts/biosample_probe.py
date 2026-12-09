import json, glob, re, sys, collections
f = "/work/incoming/a54fbe80d95590a674f2c3c0d657a192ebe462763fe141a47e5f648b389a8467.json"
d = json.load(open(f))
res = d.get("result", {})
keys = collections.Counter(); ex = []
for u in res.get("uids", []):
    r = res[u]
    txt = r.get("sampledata", "") or ""
    for k in re.findall(r'attribute_name="([^"]+)"', txt):
        keys[k] += 1
    if len(ex) < 3:
        ex.append({"acc": r.get("accession"), "title": r.get("title"), "attrs": re.findall(r'attribute_name="([^"]+)"[^>]*>([^<]*)<', txt)})
out = {"n_records": len(res.get("uids", [])), "attribute_names": keys, "examples": ex,
       "fields_beyond_catalog": [k for k in keys if re.search(r"genotype|duration|dose|replic|time|stress|concentration", k, re.I)]}
json.dump(out, open("/work/qc/biosample_probe.json", "w"), indent=1)
print(json.dumps(out)[:1500], file=sys.stderr)
