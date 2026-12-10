#!/usr/bin/env python3
"""tximport-check consumer (copy of the frozen quant_one.py with two changes: salmon --gcBias --seqBias, and
quant.sf plus the tx2gene table are kept in the output folder). Original description:
Frozen stream_quant consumer: one sequencing run -> gene-level counts (fastp trimming -> salmon -> sum per gene).
  quant_one.py --manifest M.json --index-dir DIR --out OUT --unit RUN --cohort-manifest C.tsv --index-plan P.json
               [--layout-table layout_table.tsv]
Reads the unit's files (manifest 'files'): one SRA object, or gzip FASTQ (2 files = paired).
Species from the cohort manifest; transcriptome FASTA and gene-id rule from index_plan.json.
Layout rule (SRA objects): offline `vdb-dump <object> -R 1-1000 -C READ_LEN,READ_TYPE`; count per spot the reads
with READ_TYPE biological and READ_LEN > 0; the majority count decides (2 = paired, 1 = single). The archived
SRA XML LIBRARY_LAYOUT (frozen layout_table.tsv) is compared; when they disagree the vdb-dump layout is used
and both are recorded in layout.json. No network probe (no fasterq-dump -N/-X).
fastp adapters are explicit (--stdin disables auto-detection): single-end TruSeq read-1 adapter; paired-end
--interleaved_in --detect_adapter_for_pe plus read-1 and read-2 adapters.
Trimmed reads are gzip under $TMPDIR and deleted before exit (no named pipes)."""
import argparse, csv, collections, gzip, json, os, re, shutil, subprocess, sys

AD1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
AD2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

ap = argparse.ArgumentParser()
ap.add_argument("--manifest", required=True)
ap.add_argument("--index-dir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--unit", required=True)
ap.add_argument("--cohort-manifest", required=True)
ap.add_argument("--index-plan", required=True)
ap.add_argument("--layout-table", default="/work/layout_table.tsv")
a = ap.parse_args()
cpus = os.environ.get("YG_CPUS", "4")
tmp = os.environ.get("TMPDIR", "/work/.scratch")
os.makedirs(a.out, exist_ok=True)
os.makedirs(tmp, exist_ok=True)
man = json.load(open(a.manifest))
files = man["files"]
sp = None
for r in csv.DictReader(open(a.cohort_manifest), delimiter="\t"):
    if r["run_accession"] == a.unit:
        sp = r["species"].replace(" ", "_")
if sp is None:
    sys.exit("unit not in cohort manifest")
plan = json.load(open(a.index_plan)).get(sp)
if not plan:
    sys.exit("no transcriptome for " + sp)
typ = plan["id_type"]

xml_layout = None
if os.path.exists(a.layout_table):
    for l in open(a.layout_table):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0] == a.unit:
            xml_layout = f[1].upper()


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if p.returncode != 0:
        sys.exit("FAILED %s\n%s" % (cmd[0], p.stderr[-1500:]))
    return p


def gene_of(h):
    tid = h.split()[0]
    if typ == "gene_tag":
        m = re.search(r"gene:(\S+)", h)
    elif typ == "locus_tag":
        m = re.search(r"\[locus_tag=([^\]]+)\]", h)
    elif typ == "bracket_gene":
        m = re.search(r"\[gene=([^\]]+)\]", h)
    else:
        return re.sub(r"\.\d+$", "", tid)
    return m.group(1) if m else re.sub(r"\.\d+$", "", tid)


def vdb_layout(obj):
    """Returns (layout, histogram of biological reads per spot, head of the raw output)."""
    p = run(["vdb-dump", obj, "-R", "1-1000", "-C", "READ_LEN,READ_TYPE"])
    txt = p.stdout
    lens, types = [], []
    for l in txt.splitlines():
        l = l.strip()
        if l.startswith("READ_LEN:"):
            lens.append([int(x) for x in re.findall(r"\d+", l.split(":", 1)[1])])
        elif l.startswith("READ_TYPE:"):
            types.append([x.strip() for x in l.split(":", 1)[1].split(",")])
    hist = collections.Counter()
    for ln, ty in zip(lens, types):
        hist[sum(1 for x, t in zip(ln, ty) if x > 0 and "BIOLOGICAL" in t.upper())] += 1
    lay = None
    if hist:
        n = hist.most_common(1)[0][0]
        lay = {1: "SINGLE", 2: "PAIRED"}.get(n)
    return lay, {str(k): v for k, v in sorted(hist.items())}, txt[:400]


idx = os.path.join(a.index_dir, sp)
t2g = idx + ".tx2gene.tsv"
if not (os.path.exists(os.path.join(idx, "info.json")) and os.path.exists(t2g)):
    os.makedirs(a.index_dir, exist_ok=True)
    fa = os.path.join(tmp, sp + ".tx.fa")
    seen = set()
    with gzip.open(plan["fasta"], "rt", errors="replace") as fh, open(fa, "w") as o, open(t2g + ".part", "w") as m:
        keep = False
        for l in fh:
            if l[0] == ">":
                h = l[1:].strip()
                tid = h.split()[0]
                keep = tid not in seen
                if keep:
                    seen.add(tid)
                    o.write(">" + tid + "\n")
                    m.write("%s\t%s\n" % (tid, gene_of(h)))
            elif keep:
                o.write(l)
    os.replace(t2g + ".part", t2g)
    run(["salmon", "index", "-t", fa, "-i", idx, "-k", "31", "-p", cpus])
    os.remove(fa)
tx2 = dict(l.rstrip("\n").split("\t") for l in open(t2g))

is_sra = not re.search(r"\.(gz|fastq|fq)$", files[0])
t1 = os.path.join(tmp, a.unit + "_t1.fq.gz")
t2 = os.path.join(tmp, a.unit + "_t2.fq.gz")
fj = os.path.join(a.out, "fastp.json")
fh_html = os.path.join(tmp, a.unit + "_fastp.html")
info = {"unit": a.unit, "species": sp, "id_type": typ, "files": len(files), "sra_xml_layout": xml_layout}
ADP = ["--adapter_sequence", AD1]
ADP_PE = ["--detect_adapter_for_pe", "--adapter_sequence", AD1, "--adapter_sequence_r2", AD2]
if not is_sra:
    paired = len(files) == 2
    info["layout_source"] = "fastq_file_count"
    cmd = ["fastp", "-i", files[0], "-o", t1, "-j", fj, "-h", fh_html, "-z", "1", "-w", cpus]
    if paired:
        cmd += ["-I", files[1], "-O", t2] + ADP_PE
    else:
        cmd += ADP
    info["fastp_args"] = cmd[1:]
    run(cmd)
    open(os.path.join(a.out, "vdb_validate.txt"), "w").write("FASTQ input; MD5 verified by the controller\n")
else:
    obj = os.path.join(tmp, a.unit + ".sra")
    if os.path.lexists(obj):
        os.remove(obj)
    os.symlink(os.path.abspath(files[0]), obj)
    v = run(["vdb-validate", obj])
    open(os.path.join(a.out, "vdb_validate.txt"), "w").write((v.stdout or "") + (v.stderr or ""))
    vl, hist, head = vdb_layout(obj)
    info.update({"vdb_dump_layout": vl, "vdb_dump_bio_reads_per_spot": hist, "vdb_dump_head": head})
    if vl is None:
        if xml_layout is None:
            sys.exit("layout undeterminable (vdb-dump empty, no XML layout)")
        lay, info["layout_source"] = xml_layout, "sra_xml (vdb-dump gave no result)"
    else:
        lay, info["layout_source"] = vl, "vdb_dump"
    info["layout_disagreement"] = bool(xml_layout and xml_layout != lay)
    paired = lay == "PAIRED"
    fq = ["fasterq-dump", obj, "--stdout", "--split-spot", "--skip-technical", "-t", tmp, "-e", cpus]
    fcmd = ["fastp", "--stdin", "-o", t1, "-j", fj, "-h", fh_html, "-z", "1", "-w", cpus]
    if paired:
        fcmd += ["--interleaved_in", "-O", t2] + ADP_PE
    else:
        fcmd += ADP
    info["fastp_args"] = fcmd[1:]
    errf = open(os.path.join(tmp, a.unit + "_fqd.err"), "w")
    p1 = subprocess.Popen(fq, stdout=subprocess.PIPE, stderr=errf)
    p2 = subprocess.Popen(fcmd, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    p1.stdout.close()
    _, e2 = p2.communicate()
    p1.wait()
    if p1.returncode != 0 or p2.returncode != 0:
        sys.exit("FAILED sra->fastp %s %s\n%s" % (p1.returncode, p2.returncode, e2[-1000:]))
    errf.close()
    os.remove(errf.name)
    os.remove(obj)
info["paired"] = paired
qd = os.path.join(tmp, a.unit + "_salmon")
sc = ["salmon", "quant", "-i", idx, "-l", "A", "--validateMappings", "--gcBias", "--seqBias", "-p", cpus, "-o", qd]
sc += ["-1", t1, "-2", t2] if paired else ["-r", t1]
run(sc)
for p in (t1, t2):
    if os.path.exists(p):
        os.remove(p)
cnt = collections.defaultdict(float)
tpm = collections.defaultdict(float)
with open(os.path.join(qd, "quant.sf")) as fh:
    next(fh)
    for l in fh:
        n, ln, el, tp, nr = l.rstrip("\n").split("\t")
        g = tx2.get(n)
        if g is not None:
            cnt[g] += float(nr)
            tpm[g] += float(tp)
with open(os.path.join(a.out, "gene_counts.tsv"), "w") as o:
    o.write("gene_id\tnum_reads\ttpm\n")
    for g in sorted(cnt):
        o.write("%s\t%.4f\t%.6f\n" % (g, cnt[g], tpm[g]))
mi = json.load(open(os.path.join(qd, "aux_info", "meta_info.json")))
json.dump({"percent_mapped": mi.get("percent_mapped"), "num_processed": mi.get("num_processed"),
           "num_mapped": mi.get("num_mapped"), "salmon_version": mi.get("salmon_version")},
          open(os.path.join(a.out, "salmon_meta_info.json"), "w"))
json.dump(info, open(os.path.join(a.out, "layout.json"), "w"), indent=1)
shutil.copy(os.path.join(qd, "quant.sf"), os.path.join(a.out, "quant.sf"))
shutil.copy(t2g, os.path.join(a.out, "tx2gene.tsv"))
shutil.rmtree(qd, ignore_errors=True)
print("ok", a.unit, sp, info.get("layout_source"), mi.get("percent_mapped"), file=sys.stderr)
