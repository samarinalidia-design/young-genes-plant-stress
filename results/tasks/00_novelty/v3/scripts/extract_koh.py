import re, json, sys, zipfile, xml.etree.ElementTree as ET
X = "/work/incoming/6f2107fc32b73ef42ccdbae1b49cdf5d15361710b965801066f706f2cf7ab827.xml"
root = ET.parse(X).getroot()
def txt(e): return re.sub(r"\s+", " ", "".join(e.itertext())).strip()
out = {"title": txt(root.find(".//article-title")) if root.find(".//article-title") is not None else None}
ab = root.find(".//abstract")
out["abstract"] = txt(ab) if ab is not None else None
# section headings
secs = []
for s in root.iter("sec"):
    t = s.find("title")
    if t is not None: secs.append(txt(t))
out["sections"] = secs
kw = re.compile(r"87 ?%|orphan|species-specific|lineage-specific|phylostrat|OrthoFinder|orthogroup|homolog|BLAST|DIAMOND|E-value|enrich|background|denominator|unit|age|young|de novo|families|family|Fisher|hypergeometric|exclu|log2|padj|FDR|threshold|differentially", re.I)
hits = []
for p in root.iter("p"):
    for sent in re.split(r"(?<=[.;])\s+", txt(p)):
        if kw.search(sent) and re.search(r"87 ?%|orphan|species-specific|lineage-specific|phylostrat|OrthoFinder|orthogroup|BLAST|DIAMOND|E-value|background|denominator|exclu|hypergeometric|Fisher|log2|padj|FDR|threshold|differentially|de novo|young", sent, re.I):
            hits.append(sent[:600])
out["n_hits"] = len(hits)
out["hits"] = hits[:150]
# figure/table captions
caps = [txt(c)[:500] for c in root.iter("caption")]
out["captions"] = caps[:40]
json.dump(out, open("/work/koh_extract.json", "w"), indent=1)
# supplement xlsx: sheet names and first rows
xl = "/datasets/metadata/objects/4106aaa365b4239213fc1624da46684144d14bc84187d31b575cb3fceb56e3f7.xlsx"
res = {}
try:
    z = zipfile.ZipFile(xl)
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    res["sheets"] = [s.get("name") for s in wb.find("m:sheets", ns)]
    ss = []
    try:
        for si in ET.iterparse(z.open("xl/sharedStrings.xml")):
            pass
    except Exception: pass
    sst = ET.parse(z.open("xl/sharedStrings.xml")).getroot()
    ss = ["".join(si.itertext()) for si in sst]
    res["names"] = [n for n in z.namelist() if n.startswith("xl/worksheets/")]
    heads = {}
    for n in res["names"]:
        if not n.endswith(".xml"): continue
        rows = []
        for ev, el in ET.iterparse(z.open(n), events=("end",)):
            if el.tag.endswith("}row"):
                vals = []
                for c in el:
                    v = c.find("m:v", ns)
                    if v is None: continue
                    vals.append(ss[int(v.text)][:80] if c.get("t") == "s" else v.text)
                rows.append(vals[:12]); el.clear()
                if len(rows) >= 4: break
        heads[n] = rows
    res["heads"] = heads
except Exception as e:
    res["error"] = repr(e)
json.dump(res, open("/work/koh_supp_heads.json", "w"), indent=1)
print(out["n_hits"], res.get("sheets"), res.get("error"), file=sys.stderr)
