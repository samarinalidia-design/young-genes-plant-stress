"""Revision 2 of the age classes (outcome-blind; no expression data).
Starts from the accepted pass-2 table /previous/features.tsv and adds
 A3 synteny (MCScanX + miniprot window search, qc from scripts/synteny.py) -> young genes with a strong homolog in the syntenic window of an
    outgroup older than 70 Ma become intermediate/ancient; weak window hits -> unresolved; step 4 Dollo loss reconciliation (flag only);
 A4 equal-density rule: primary stays strict (full-density) + density gate; matched-density sensitivity (subsample the 70-130 Ma bin of every
    focal species to the smallest focal-species count M, seeded draws) and n_Y per focal species;
 A5 cut-off sensitivity (50..120 Ma) on the consensus tree and on the dated tree (qc/dated_divergence.tsv when available);
 A6 declarations.
Usage: age_final.py --out /work"""
import argparse, collections, glob, hashlib, json, os, random, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import divergence_table, TREE
ap = argparse.ArgumentParser(); ap.add_argument("--out", default="/work"); a = ap.parse_args()
OUT = a.out; PREV = "/previous"; REF = PREV + "/ref"; os.makedirs(f"{OUT}/qc", exist_ok=True)
YOUNG_MAX, ANCIENT_MIN, BIT_MIN, LOSS_FLAG, NDRAW, SEED = 70.0, 430.0, 35.0, 4, 50, 20261206
CUTS = [50, 55, 60, 70, 80, 90, 100, 120]
D = divergence_table(); tree_sp = {x for x, _ in D}
sps = json.load(open(f"{REF}/panel_species.json")); genomes = json.load(open(f"{REF}/genomes.json"))
SP = list(sps) + [g for g in genomes if g not in sps]; sidx = {s: i for i, s in enumerate(SP)}
F0 = pd.read_csv(f"{PREV}/features.tsv", sep="\t", dtype=str, keep_default_na=False)
cols = list(F0.columns)
audit = json.load(open(f"{PREV}/age_audit.json")); evid = json.load(open(f"{PREV}/age_evidence.json"))
foc = list(F0.species.unique())
# dated tree divergences
Dd, dated_info = dict(D), json.load(open(f"{OUT}/qc/dated_tree_summary.json")) if os.path.exists(f"{OUT}/qc/dated_tree_summary.json") else {"status": "not_run"}
if dated_info.get("status") == "ok":
    for r in pd.read_csv(f"{OUT}/qc/dated_divergence.tsv", sep="\t").itertuples(index=False):
        Dd[(r.sp_a, r.sp_b)] = Dd[(r.sp_b, r.sp_a)] = float(r.dated_Ma)
# genome-search hits (decoy calibrated as in pass 2)
gh = {}
for f in sorted(glob.glob(f"{REF}/genome_hits_v2/*.tsv")):
    g = os.path.basename(f)[:-4]; h = pd.read_csv(f, sep="\t", dtype={"query": str})
    dec = h[h["query"].str.startswith("DECOY_")]; real = h[~h["query"].str.startswith("DECOY_")]
    thr = max(60.0, float(dec.ms.max()) if len(dec) else 0.0)
    for qq in real[(real.ms >= thr) & (real.pos_frac >= .45) & (real.qcov >= .5)]["query"]:
        s, p = qq.split("|", 1); gh.setdefault((s, p), set()).add(g)
# synteny results
syn = pd.concat([pd.read_csv(f, sep="\t", dtype={"gene_id": str, "protein_id": str}) for f in sorted(glob.glob(f"{OUT}/synteny/*__*.tsv"))], ignore_index=True) \
    if glob.glob(f"{OUT}/synteny/*__*.tsv") else pd.DataFrame(columns=["species", "gene_id", "outgroup", "divergence_Ma", "status"])
# ---------------- support masks per gene ----------------
def cls_call(mask, dvec, cut):
    far, m = [], mask
    while m:
        low = m & -m; i = low.bit_length() - 1; m ^= low
        if dvec[i] > cut: far.append(dvec[i])
    far.sort(reverse=True)
    if not far: return "young", 0.0
    if len(far) == 1: return "unresolved", far[0]
    return ("ancient" if far[1] >= ANCIENT_MIN else "intermediate"), far[1]

SUP, DV, DVd, PROF = {}, {}, {}, {}
for sp in foc:
    sd = f"{REF}/{sp}"
    u = pd.read_csv(f"{sd}/universe.tsv", sep="\t", dtype=str, keep_default_na=False)
    pid2gid = {p: g for g, p in zip(u.gene_id, u.canonical_protein) if p}
    dv = [D.get((sp, s), 0.0) for s in SP]; dvd = [Dd.get((sp, s), 0.0) for s in SP]; DV[sp], DVd[sp] = dv, dvd
    m = collections.defaultdict(int)
    z = np.load(f"{sd}/pass1.npz", allow_pickle=False); zs = [str(x) for x in z["species"]]
    p2g = dict(l.rstrip("\n").split("\t") for l in open(f"{sd}/protein_to_gene.tsv"))
    ok = np.array([(s in tree_sp) and s != sp for s in zs]); colidx = [sidx[s] for s in zs]
    r_, c_ = np.nonzero((z["bits"] >= BIT_MIN) & ok[None, :]); q = z["qids"]
    for r, c in zip(r_, c_):
        g = p2g.get(str(q[r]))
        if g is not None: m[g] |= 1 << colidx[c]
    PROF[sp] = os.path.exists(f"{sd}/profile_best.tsv")
    if PROF[sp]:
        for r in pd.read_csv(f"{sd}/profile_best.tsv", sep="\t", dtype=str).itertuples(index=False):
            g = pid2gid.get(r.query.split("|", 1)[1])
            if g and r.panel_species in sidx and D.get((sp, r.panel_species), 0) > 0: m[g] |= 1 << sidx[r.panel_species]
    for pid, g in pid2gid.items():
        for gs in gh.get((sp, pid), ()):
            if gs in sidx and D.get((sp, gs), 0) > 0: m[g] |= 1 << sidx[gs]
    SUP[sp] = m
# ---------------- recompute classes (unified rule) for concordance and sweeps ----------------
dens_ok = {sp: bool(audit["species"][sp]["density_ok"]) for sp in foc}
rows_new, sweep, conc = [], {}, {}
Fi = F0.set_index(["species", "gene_id"])
Fidx = {}
for sp in foc: Fidx[sp] = F0[F0.species == sp]
def minprim(r): return r.include_primary == "1"
calc_prev = {}
for sp in foc:
    d = Fidx[sp]; dv, dvd = DV[sp], DVd[sp]; cache = {}
    cnt = collections.defaultdict(lambda: collections.Counter()); agree = collections.Counter()
    for r in d.itertuples(index=False):
        cl = int(r.cds_length) if r.cds_length not in ("", "NA") else 0
        if cl / 3 - 1 < 60: continue
        mk = SUP[sp].get(r.gene_id, 0)
        for tag, vec in (("consensus", dv), ("dated", dvd)):
            if tag == "dated" and dated_info.get("status") != "ok": continue
            for cut in CUTS:
                key = (mk, tag, cut)
                if key not in cache: cache[key] = cls_call(mk, vec, cut)[0]
                c = cache[key]
                if c == "young" and (not dens_ok[sp] or not PROF[sp]): c = "unresolved"
                cnt[(tag, cut)][(c, "primary" if minprim(r) else "excluded")] += 1
                if tag == "consensus" and cut == 70:
                    calc_prev[(sp, r.gene_id)] = c
                    agree[(c == r.age_class)] += 1
    sweep[sp] = {f"{t}@{c}Ma": {"young_all": v[("young", "primary")] + v[("young", "excluded")], "young_primary": v[("young", "primary")]} for (t, c), v in cnt.items()}
    conc[sp] = {"agree": agree[True], "disagree": agree[False]}
# ---------------- matched density (A4) ----------------
binp = {}
for sp in foc:
    binp[sp] = [i for i, s in enumerate(SP) if s in sps and s in tree_sp and s != sp and 70 < D.get((sp, s), 0) <= 130]
M = min(len(v) for v in binp.values())
matched, mrows = {}, []
for sp in foc:
    B = binp[sp]; binall = [i for i, s in enumerate(SP) if 70 < D.get((sp, s), 0) <= 130]
    bm = sum(1 << i for i in binall); rng = random.Random(SEED + int(hashlib.md5(sp.encode()).hexdigest()[:6], 16))
    draws = [rng.sample(B, M) for _ in range(NDRAW if len(B) > M else 1)]
    kms = [sum(1 << i for i in k) if len(B) > M else sum(1 << i for i in B) for k in draws]
    dv = DV[sp]; mcache = {}; prim_young = 0; mat_young = 0; mat_mean = 0.0
    for r in Fidx[sp].itertuples(index=False):
        cl = int(r.cds_length) if r.cds_length not in ("", "NA") else 0
        if cl / 3 - 1 < 60 or not minprim(r): continue
        mk = SUP[sp].get(r.gene_id, 0); ok_dens = dens_ok[sp] and PROF[sp]
        fr = 0.0
        if not (mk & bm):
            fr = float(cls_call(mk, dv, YOUNG_MAX)[0] == "young" and ok_dens)
        else:
            for km in kms:
                key = (mk & ~bm) | (mk & km)
                if key not in mcache: mcache[key] = cls_call(key, dv, YOUNG_MAX)[0]
                fr += (mcache[key] == "young" and ok_dens)
            fr /= len(kms)
        mat_mean += fr; mat_young += fr >= 0.5; prim_young += r.age_class == "young"
        if fr >= 0.5 and r.age_class != "young": mrows.append((sp, r.gene_id, r.age_class, round(fr, 3)))
    matched[sp] = {"n_bin_70_130_proteomes": len(B), "n_bin_incl_genome_only": len(binall), "M_reference": M, "draws": len(kms),
                   "n_young_primary_strict_pass2": prim_young, "n_young_primary_matched_density(frac>=0.5)": int(mat_young),
                   "expected_young_primary_matched": round(mat_mean, 1)}
pd.DataFrame(mrows, columns=["species", "gene_id", "primary_class", "matched_young_fraction"]).to_csv(f"{OUT}/qc/matched_density_young.tsv", sep="\t", index=False)
# ---------------- Dollo loss reconciliation (step 4, flag only) ----------------
nodes = []   # (age, children idx, lmask)
datamask = sum(1 << sidx[s] for s in sps if s in tree_sp)
def build(n):
    if isinstance(n, str):
        nodes.append((0, [], (1 << sidx[n]) if n in sidx and (datamask >> sidx[n] & 1) else 0)); return len(nodes) - 1
    ch = [build(c) for c in n[1]]; lm = 0
    for c in ch: lm |= nodes[c][2]
    nodes.append((n[0], ch, lm)); return len(nodes) - 1
root = build(TREE); order = sorted(range(len(nodes)), key=lambda i: bin(nodes[i][2]).count("1"))
dcache = {}
def dollo(pres):
    if pres in dcache: return dcache[pres]
    for i in order:
        if nodes[i][2] & pres == pres and nodes[i][2]: nd = i; break
    def rec(n):
        t = 0
        for c in nodes[n][1]:
            lm = nodes[c][2]
            if lm & pres: t += rec(c)
            elif lm: t += 1
        return t
    dcache[pres] = (nodes[nd][0], rec(nd)); return dcache[pres]
dollo_stats = {}
# ---------------- synteny application + final table ----------------
SYN_STRONG = {"hit_strong_in_window", "anchor_annotated_homolog"}
S = {}
if len(syn):
    for r in syn.itertuples(index=False): S.setdefault((r.species, r.gene_id), []).append((r.outgroup, float(r.divergence_Ma), r.status))
out_frames, nY = [], {}
for sp in foc:
    d = Fidx[sp].copy(); node, cls, orig, evi = [], [], [], []; ch = collections.Counter(); lossn = collections.Counter(); flagged = 0
    for r in d.itertuples(index=False):
        c, nd, o, e = r.age_class, r.age_node, r.gene_origin, r.age_evidence_id
        sl = S.get((sp, r.gene_id))
        if c == "young" and sl:
            far = [x for x in sl if x[1] > YOUNG_MAX]
            strong = [x for x in far if x[2] in SYN_STRONG]; weak = [x for x in far if x[2] == "hit_weak_in_window"]
            tag = ";".join(f"{x[0]}:{x[2]}" for x in sl)
            if strong:
                A = max(x[1] for x in strong); c = "ancient" if A >= ANCIENT_MIN else "intermediate"; o = "conserved_ancient" if c == "ancient" else "conserved_intermediate"
                nd = f"{A:g}Ma|synteny_contradicted_young({tag})|" + nd; e = "SYNTENY_MCSCANX_MINIPROT_v1"; ch["young->" + c] += 1
            elif weak:
                c = "unresolved"; o = "unresolved"; nd = f"NA|synteny_weak_window_hit({tag})|" + nd; e = "SYNTENY_MCSCANX_MINIPROT_v1"; ch["young->unresolved_weak_syntenic_hit"] += 1
            else:
                nd = nd + f"|syn({tag})"; ch["young_kept_" + ("empty_window" if any(x[2] == "empty_window" for x in sl) else "no_informative_window")] += 1
        mk = SUP[sp].get(r.gene_id, 0)
        if mk:
            age, L = dollo((mk & datamask) | (1 << sidx[sp]))
            lossn[min(L, 8)] += 1
            if L >= LOSS_FLAG:
                nd += f"|dollo_origin={age:g}Ma;independent_losses={L}"; flagged += 1
        node.append(nd); cls.append(c); orig.append(o); evi.append(e)
    d["age_class"], d["age_node"], d["gene_origin"], d["age_evidence_id"] = cls, node, orig, evi
    out_frames.append(d)
    prim = d.include_primary == "1"
    nY[sp] = {"young_all": int((d.age_class == "young").sum()), "young_primary": int(((d.age_class == "young") & prim).sum()),
              "young_primary_before_synteny": int(((Fidx[sp].age_class == "young") & prim).sum()), "synteny_changes": dict(ch),
              "class_counts": dict(collections.Counter(cls))}
    dollo_stats[sp] = {"genes_with_support": len(SUP[sp]), "loss_histogram(8=>=8)": dict(sorted(lossn.items())), f"flagged_losses>={LOSS_FLAG}": flagged}
OUT_F = pd.concat(out_frames)
OUT_F.to_csv(f"{OUT}/features.tsv", sep="\t", index=False, columns=cols)
# ---------------- audit + evidence ----------------
for sp in foc:
    s = audit["species"][sp]; s["class_counts_pass2"] = s["class_counts"]; s["class_counts"] = nY[sp]["class_counts"]
    s["synteny"] = nY[sp]["synteny_changes"]; s["dollo_loss"] = dollo_stats[sp]
syn_sum = {}
if len(syn):
    for (o, st), n in syn.groupby(["outgroup", "status"]).size().items(): syn_sum.setdefault(o, {})[st] = int(n)
    dec = int(syn.decoy_strong_in_window.sum())
else: dec = None
audit["revision2"] = {
    "A3_synteny": {"method": "MCScanX -b 2 -s 4 -k 40 -m 25 -e 1e-5 on DIAMOND --more-sensitive -e 1e-5 -k 5 -b 1 -c 4 hits of young genes and +-5 gene neighbours vs nearest annotated outgroup (near) and nearest >70 Ma (far); miniprot -N 5 of young protein and reversed decoy within the flanking-anchor window (+-10 kb)",
                   "rule": "strong window hit (ms>=max(60,max decoy), pos>=0.45, qcov>=0.5) or collinear annotated homolog in outgroup older than 70 Ma -> intermediate/ancient; weak (ms 30..thr) -> unresolved; empty window or no block -> unchanged, tagged",
                   "status_counts_by_outgroup": syn_sum, "decoy_strong_in_window_total": dec, "n_pairs_done": len(glob.glob(f"{OUT}/synteny/*__*.tsv")),
                   "log": "qc/synteny_log.json"},
    "A3_step4_dollo": {"rule": f"Dollo reconciliation on consensus tree over proteome species; flag independent losses >= {LOSS_FLAG} (flag only, class unchanged); presence = pass1 DIAMOND, profile, genome supports; gene trees NOT built", "per_species": dollo_stats},
    "A4_equal_density": {"primary_rule": "strict full-density young (no support species >70 Ma by DIAMOND, profile or genome search) AND focal species passes density gate (>=4 proteomes 70-130, >=2 130-300, >=3 300-1100 Ma) AND profile search done; protein >=60 aa",
                         "matched_density_sensitivity": matched, "M_reference": M,
                         "note": "matched-density young set adds genes whose far support lies only in dropped 70-130 Ma species; listed in qc/matched_density_young.tsv; genome-only outgroups in the bin are dropped from matched calls",
                         "n_Y_per_focal_species": nY},
    "A5_dated_tree": dated_info,
    "A5_cutoff_sensitivity": {"cuts_Ma": CUTS, "per_species": sweep,
                              "caveat": "cuts <=70 fully supported by profile/genome evidence; cuts >70 are lower-bound (genes newly young at higher cuts have pass-1 evidence only)"},
    "concordance_unified_rule_vs_pass2_cut70": conc,
    "A6_declarations": ["No cross-species orthogroup variant is computed: the orthogroup column is a within-species paralog family id (mmseqs 80/50/30% aa), not a cross-species orthogroup.",
                        "Mappability = GenMap 1.3.0 on canonical CDS (transcript-level, K/E in ref/mappability_summary.json), not genome-wide."]}
audit["limits"] = [x for x in audit.get("limits", []) if "synteny / ancestral-locus" not in x] + [
    "synteny run only for young candidates vs two annotated outgroups per focal species; empty syntenic window does not prove de novo origin (loss, rearrangement, assembly gaps remain)",
    "gene trees not built (IQ-TREE/OrthoFinder installed); Dollo loss reconciliation uses presence from similarity searches only",
    "young = lineage_restricted_candidate; not de novo, not unannotated, not function"]
json.dump(audit, open(f"{OUT}/age_audit.json", "w"), indent=1, default=str)
evid["evidence_types"]["SYNTENY_MCSCANX_MINIPROT_v1"] = audit["revision2"]["A3_synteny"]
evid["dated_tree"] = dated_info; evid["tree_note"] = "consensus node ages (common.py) remain the primary calibration; dated-tree divergences are a sensitivity (see dated_tree and age_audit.revision2.A5)"
json.dump(evid, open(f"{OUT}/age_evidence.json", "w"), indent=1)
print(json.dumps({sp: {k: v for k, v in nY[sp].items() if k != "class_counts"} for sp in foc})[:3000], file=sys.stderr)
print(json.dumps({"M": M, "matched": matched})[:2000], file=sys.stderr)
