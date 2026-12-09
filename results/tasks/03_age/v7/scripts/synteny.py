"""S06 step 3: synteny of young candidates against annotated outgroup genomes (MCScanX) + protein-to-genome search (miniprot)
of the candidate protein inside the predicted orthologous window (annotated or unannotated locus). No expression data.
Per focal species F (all species with young genes in /previous/features.tsv) two outgroups O are used, chosen from the species that
have a genome FASTA in /previous/ref/genomes.json AND a RefSeq-style GFF + proteome and scaffold N50 >= 1 Mb:
  O_near = smallest divergence to F; O_far = smallest divergence > 70 Ma (the boundary outgroup of the young cut-off).
Only young genes and their +-NB annotated neighbours (by gene order) enter DIAMOND; all F and O genes enter the MCScanX gff
(so gene ranks are right). DIAMOND -b 1 -c 4 (< 8 GB). MCScanX -b 2 -s 4 -k 40 -m 25 -e 1e-5.
Window = interval between the two collinear anchors that flank the young gene (O coordinates, +-PAD). Decoys = reversed proteins.
Per (F,O) result: /work/synteny/F__O.tsv ; resumable. Usage: synteny.py --budget 36000 [--only Species]"""
import argparse, collections, gzip, json, os, re, subprocess, sys, time, shutil
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import slug, load_panel, url_index, find_file, opener, fasta, divergence_table
ap = argparse.ArgumentParser(); ap.add_argument("--budget", type=int, default=36000); ap.add_argument("--only", default="")
ap.add_argument("--nb", type=int, default=5); a = ap.parse_args()
T0 = time.time(); CPUS = os.environ.get("YG_CPUS", "4"); TMP = os.environ.get("TMPDIR", "/work/.scratch")
PREV = "/previous/ref"; OUT = "/work/synteny"; os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)
PAD, MAXWIN, NB = 10000, 3_000_000, a.nb
D = divergence_table(); panel = load_panel(); idx = url_index()
rows = {slug(r["species"]): r for r in panel}
genomes = json.load(open(f"{PREV}/genomes.json")); prep = json.load(open(f"{PREV}/prep_summary.json"))["assemblies"]
log = {}; os.makedirs("/work/qc", exist_ok=True)

def parse_gff(path):
    genes, tr_parent, cds_len, cds_pid = {}, {}, collections.Counter(), {}
    with opener(path) as f:
        for ln in f:
            if ln[0] == "#": continue
            c = ln.rstrip("\n").split("\t")
            if len(c) < 9: continue
            at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
            t = c[2]
            if t in ("gene", "pseudogene"): genes[at.get("ID", "")] = (c[0], int(c[3]), int(c[4]))
            elif t == "CDS":
                tr = at.get("Parent", "").split(",")[0]; cds_len[tr] += int(c[4]) - int(c[3]) + 1
                if "protein_id" in at: cds_pid[tr] = at["protein_id"]
            elif "ID" in at and "Parent" in at: tr_parent[at["ID"]] = at["Parent"].split(",")[0]
    best, pid2gene = {}, {}
    for tr, L in cds_len.items():
        g = tr_parent.get(tr, tr)
        if g not in genes or tr not in cds_pid: continue
        pid2gene[cds_pid[tr]] = g
        if g not in best or L > best[g][0] or (L == best[g][0] and cds_pid[tr] < best[g][1]): best[g] = (L, cds_pid[tr])
    return genes, best, pid2gene

def ok_assembly(sp):
    r = rows.get(sp)
    if not r or sp not in genomes or sp == "Camellia_sinensis": return False
    st = prep.get(sp, {})
    try: n50 = float(r["scaffold_n50"])
    except ValueError: n50 = 0
    return bool(st.get("protein") and st.get("gff") and find_file(idx, r, "genomic.gff.gz")) and n50 >= 1e6

def write_fa(path, items):
    with open(path, "w") as o:
        for h, s in items: o.write(f">{h}\n{s}\n")

feat = pd.read_csv("/previous/features.tsv", sep="\t", dtype=str, keep_default_na=False, usecols=["species", "gene_id", "age_class"])
young = feat[feat.age_class == "young"]
pool = [s for s in sorted(rows) if ok_assembly(s)]
log["outgroup_pool"] = pool
panel_prot = None
def panel_proteins():
    global panel_prot
    if panel_prot is None: panel_prot = dict(fasta(f"{PREV}/panel_proteins.faa"))
    return panel_prot

for F in sorted(young.species.unique()):
    if a.only and F != a.only: continue
    if F not in rows: log[F] = "no_panel_row"; continue
    cand = sorted([(D[(F, o)], o) for o in pool if o != F and (F, o) in D])
    near = cand[0][1] if cand else None
    far = next((o for d, o in cand if d > 70), None)
    Os = [o for o in dict.fromkeys([near, far]) if o]
    log[F] = {"outgroups": [(o, D[(F, o)]) for o in Os]}
    if not Os: continue
    if time.time() - T0 > a.budget: log[F]["status"] = "deferred(budget)"; continue
    todo = [o for o in Os if not os.path.exists(f"{OUT}/{F}__{o}.tsv")]
    if not todo: log[F]["status"] = "done"; continue
    wd = f"{TMP}/syn_{F}"; shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
    try:
        gF, bestF, p2gF = parse_gff(find_file(idx, rows[F], "genomic.gff.gz"))
        u = pd.read_csv(f"{PREV}/{F}/universe.tsv", sep="\t", dtype=str, keep_default_na=False)
        u = u[u.canonical_protein != ""]
        g2pid = dict(zip(u.gene_id, u.canonical_protein))
        pid2gid = {p: g for g, p in g2pid.items()}
        # focal gene order from GFF coordinates of canonical proteins
        loc = []
        for pid, g in p2gF.items():
            if pid in pid2gid: loc.append((gF[g][0], gF[g][1], gF[g][2], pid))
        loc = sorted(set(loc)); rank = {p: i for i, (_, _, _, p) in enumerate(loc)}
        yg = set(young[young.species == F].gene_id); ypid = {g2pid[g]: g for g in yg if g2pid.get(g) in rank}
        Q = set()
        for p in ypid:
            r = rank[p]
            for k in range(max(0, r - NB), min(len(loc), r + NB + 1)): Q.add(loc[k][3])
        cp = dict(fasta(f"{PREV}/{F}/canonical_prot.faa"))
        qitems = [(f"f_{p}", cp[f"{F}|{p}"]) for p in Q if f"{F}|{p}" in cp]
        write_fa(f"{wd}/q.faa", qitems)
        log[F]["n_young_with_coords"] = len(ypid); log[F]["n_query_proteins"] = len(qitems)
    except Exception as ex:
        log[F]["status"] = f"focal_prep_failed {type(ex).__name__}: {ex}"; continue
    for O in todo:
        if time.time() - T0 > a.budget: log[F][O] = "deferred(budget)"; continue
        res = []
        try:
            gO, bestO, p2gO = parse_gff(find_file(idx, rows[O], "genomic.gff.gz"))
            repO = {pid for (_, pid) in bestO.values()}
            pp = panel_proteins()
            write_fa(f"{wd}/o.faa", [(f"o_{k.split('|', 1)[1]}", s) for k, s in pp.items() if k.startswith(O + "|") and k.split("|", 1)[1] in repO])
            subprocess.run(["diamond", "makedb", "--in", f"{wd}/o.faa", "-d", f"{wd}/o", "-p", CPUS], check=True, capture_output=True)
            subprocess.run(["diamond", "blastp", "-d", f"{wd}/o.dmnd", "-q", f"{wd}/q.faa", "-o", f"{wd}/pair.blast", "--more-sensitive",
                            "-e", "1e-5", "-k", "5", "--max-hsps", "1", "-b", "1", "-c", "4", "-p", CPUS, "--outfmt", "6"], check=True, capture_output=True)
            with open(f"{wd}/pair.gff", "w") as o:
                for chrom, s, e, pid in loc: o.write(f"fa{re.sub(r'[^A-Za-z0-9_.]', '_', chrom)}\tf_{pid}\t{s}\t{e}\n")
                for g, (L, pid) in bestO.items():
                    ch, s, e = gO[g]; o.write(f"og{re.sub(r'[^A-Za-z0-9_.]', '_', ch)}\to_{pid}\t{s}\t{e}\n")
            subprocess.run(["MCScanX", f"{wd}/pair", "-b", "2", "-s", "4", "-k", "40", "-m", "25", "-e", "1e-5"], check=True, capture_output=True)
            pidcoord = {pid: gO[g] for g, (L, pid) in bestO.items()}
            # blocks
            blocks, cur_b = [], None
            for ln in open(f"{wd}/pair.collinearity"):
                if ln.startswith("## Alignment"): cur_b = []; blocks.append(cur_b)
                elif cur_b is not None:
                    m = re.match(r"^\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", ln)
                    if m: cur_b.append((m.group(1)[2:], m.group(2)[2:]))
            # windows per young protein
            wins = collections.defaultdict(list); anchors = {}
            for b in blocks:
                pr = sorted(((rank[f], f, o_) for f, o_ in b if f in rank and o_ in pidcoord))
                rk = [x[0] for x in pr]
                for p, g in ypid.items():
                    r = rank[p]
                    if not rk or r < rk[0] or r > rk[-1]: continue
                    for k, (rr, f, o_) in enumerate(pr):
                        if rr == r: anchors[p] = o_; break
                        if rr > r:
                            a1, a2 = pidcoord[pr[k - 1][2]], pidcoord[o_]
                            if a1[0] != a2[0]: break
                            lo, hi = min(a1[1], a1[2], a2[1], a2[2]), max(a1[1], a1[2], a2[1], a2[2])
                            wins[p].append((a1[0], lo, hi)); break
            # miniprot of young proteins with a window + decoys
            qs = [p for p in ypid if p in wins]
            items = []
            for p in qs:
                s = cp[f"{F}|{p}"]; items += [(p, s), (f"DECOY_{p}", s[::-1])]
            hits = collections.defaultdict(list)
            if items:
                write_fa(f"{wd}/y.faa", items)
                pr_ = subprocess.Popen(["miniprot", "-t", CPUS, "-N", "5", genomes[O], f"{wd}/y.faa"], stdout=subprocess.PIPE, text=True,
                                       bufsize=1 << 20, stderr=subprocess.DEVNULL)
                for ln in pr_.stdout:
                    c = ln.rstrip("\n").split("\t")
                    if len(c) < 13: continue
                    tags = {t[:2]: t[5:] for t in c[12:] if len(t) > 5}
                    try: ms = float(tags.get("ms", tags.get("AS", 0))); npos = float(tags.get("np", 0))
                    except ValueError: continue
                    if ms < 30: continue
                    ql, qs_, qe = int(c[1]), int(c[2]), int(c[3]); span = max(qe - qs_, 1)
                    hits[c[0]].append((c[5], int(c[7]), int(c[8]), ms, npos / span, span / ql))
                pr_.wait()
                if pr_.returncode: raise RuntimeError(f"miniprot rc={pr_.returncode}")
            dec_max = max([h[3] for k, v in hits.items() if k.startswith("DECOY_") for h in v] + [0.0])
            thr = max(60.0, dec_max)
            strong = lambda h: h[3] >= thr and h[4] >= 0.45 and h[5] >= 0.5
            for p, g in ypid.items():
                if p in anchors:
                    res.append((F, g, p, O, D[(F, O)], "anchor_annotated_homolog", "", "", 0, 0, thr)); continue
                if p not in wins:
                    res.append((F, g, p, O, D[(F, O)], "no_block", "", "", 0, 0, thr)); continue
                st, best, bw, dstrong = "empty_window", 0.0, "", 0
                for (ch, lo, hi) in wins[p]:
                    if hi - lo > MAXWIN: st = st if st != "empty_window" else "window_too_large"; continue
                    inw = lambda h: h[0] == ch and h[1] <= hi + PAD and h[2] >= lo - PAD
                    rh = [h for h in hits.get(p, []) if inw(h)]; dh = [h for h in hits.get(f"DECOY_{p}", []) if inw(h)]
                    dstrong += sum(1 for h in dh if strong(h))
                    if any(strong(h) for h in rh): st = "hit_strong_in_window"; best = max(best, max(h[3] for h in rh)); bw = f"{ch}:{lo}-{hi}"
                    elif rh and st not in ("hit_strong_in_window",): st = "hit_weak_in_window"; best = max(best, max(h[3] for h in rh)); bw = f"{ch}:{lo}-{hi}"
                    elif st in ("empty_window", "window_too_large") and not rh: st = "empty_window"; bw = bw or f"{ch}:{lo}-{hi}"
                res.append((F, g, p, O, D[(F, O)], st, best, bw, len(wins[p]), dstrong, thr))
            pd.DataFrame(res, columns=["species", "gene_id", "protein_id", "outgroup", "divergence_Ma", "status", "best_ms_in_window", "window",
                                       "n_windows", "decoy_strong_in_window", "ms_threshold"]).to_csv(f"{OUT}/{F}__{O}.tsv.tmp", sep="\t", index=False)
            os.replace(f"{OUT}/{F}__{O}.tsv.tmp", f"{OUT}/{F}__{O}.tsv")
            log[F][O] = {"n_blocks": len(blocks), "n_young": len(ypid), "n_window": len(wins), "n_anchor": len(anchors),
                         "status_counts": dict(collections.Counter(r[5] for r in res)), "ms_thr": thr, "sec": int(time.time() - T0)}
        except Exception as ex:
            err = getattr(ex, "stderr", b"")
            log[F][O] = f"failed {type(ex).__name__}: {ex} {err[-300:] if err else ''}"
        print(F, O, str(log[F].get(O))[:300], file=sys.stderr)
    shutil.rmtree(wd, ignore_errors=True)
    json.dump(log, open("/work/qc/synteny_log.json", "w"), indent=1, default=str)
json.dump(log, open("/work/qc/synteny_log.json", "w"), indent=1, default=str)
