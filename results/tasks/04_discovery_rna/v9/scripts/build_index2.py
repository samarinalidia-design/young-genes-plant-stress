"""04_discovery_rna v3: salmon indices built from the SAME RefSeq annotation that defines the gene universe in 03_age/features.tsv.
For each species the manifest's NCBI genomic.gff.gz with the largest gene-ID overlap with the universe is chosen; transcripts are
extracted with gffread -w (spliced exons, with UTRs) from the sibling genomic.fna.gz (fallback: cds_from_genomic.fna.gz, CDS only).
gene_id derivation replicates 03_age/prep_universe.py (locus_tag, else Name/gene, else GeneID:n; non-unique -> GeneID:n).
Outputs /work/index2/<run-species-key>/{index,tx2gene.tsv} and /work/plan/index2_audit.json.
"""
import json, os, re, gzip, subprocess, sys, collections, shutil
W = '/work'; TMP = os.environ.get('TMPDIR', W + '/.scratch'); CPUS = os.environ.get('YG_CPUS', '4')
SP = {'sorghum_bicolor': 'Sorghum_bicolor', 'beta_vulgaris': 'Beta_vulgaris', 'malus_domestica_golden': 'Malus_domestica',
      'solanum_lycopersicum_gca000188115v5cm': 'Solanum_lycopersicum', 'glycine_max': 'Glycine_max', 'medicago_truncatula': 'Medicago_truncatula'}
only = sys.argv[1:] or list(SP)
U = collections.defaultdict(set)
with open('/inputs/03_age/features.tsv') as fh:
    next(fh)
    for l in fh:
        c = l.split('\t', 2); U[c[0]].add(c[1])
idx = {}
for e in json.load(open(W + '/dataset_manifest.json')):
    u = (e.get('request') or {}).get('url')
    if u and e.get('dataset_path'): idx[u] = e['dataset_path']
gffs = [u for u in idx if u.endswith('_genomic.gff.gz') and 'ftp.ncbi.nlm.nih.gov/genomes' in u]
def opener(p): return gzip.open(p, 'rt')
def parse_gff(p):
    genes = {}; tx = {}
    with opener(p) as f:
        for ln in f:
            if ln.startswith('#'): continue
            c = ln.rstrip('\n').split('\t')
            if len(c) < 9: continue
            at = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
            if c[2] in ('gene', 'pseudogene'):
                gid = None
                for x in at.get('Dbxref', '').split(','):
                    if x.startswith('GeneID:'): gid = x
                gid = gid or at.get('ID', '')
                genes[at.get('ID', gid)] = (gid, at.get('locus_tag', ''), at.get('Name', at.get('gene', '')))
            elif 'ID' in at and 'Parent' in at and c[2] not in ('exon', 'CDS', 'five_prime_UTR', 'three_prime_UTR', 'start_codon', 'stop_codon'):
                tx[at['ID']] = at['Parent'].split(',')[0]
    cand = {k: (v[1] or v[2] or v[0]) for k, v in genes.items()}
    cnt = collections.Counter(cand.values())
    gname = {k: (cand[k] if cnt[cand[k]] == 1 else v[0]) for k, v in genes.items()}
    return gname, tx
audit = {}
for key in only:
    sp = SP[key]; uni = U[sp]; best = None
    for u in gffs:
        try:
            gname, tx = parse_gff(idx[u])
        except Exception as e:
            continue
        ov = len(set(gname.values()) & uni)
        if best is None or ov > best[0]: best = (ov, u, gname, tx)
        if ov > 0.95 * len(uni): break
    ov, u, gname, tx = best
    a = {'species': sp, 'gff_url': u, 'gff_sha256_path': idx[u], 'gff_genes': len(gname), 'overlap_with_universe': ov, 'universe_genes': len(uni)}
    fna = idx.get(u.replace('_genomic.gff.gz', '_genomic.fna.gz')); d = '%s/index2/%s' % (W, key)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    txfa = '%s/%s_tx.fa' % (TMP, key); os.makedirs(TMP, exist_ok=True)
    if fna:
        g = '%s/%s_genome.fa' % (TMP, key)
        with gzip.open(fna, 'rb') as fi, open(g, 'wb') as fo: shutil.copyfileobj(fi, fo, 1 << 24)
        gt = '%s/%s.gff3' % (TMP, key)
        # drop features with undefined strand '?' (organelle trans-spliced mRNAs) and their children; gffread aborts on them
        bad = set(); nd = 0; lines = []
        with gzip.open(idx[u], 'rt') as fi:
            for ln in fi:
                if ln.startswith('#'): lines.append(ln); continue
                c = ln.split('\t')
                if len(c) >= 9 and c[6] not in '+-.':
                    m = re.search(r'(?:^|;)ID=([^;]+)', c[8])
                    if m: bad.add(m.group(1))
                    nd += 1; continue
                lines.append(ln)
        with open(gt, 'w') as fo:
            for ln in lines:
                if bad and not ln.startswith('#'):
                    m = re.search(r'(?:^|;)Parent=([^;\n]+)', ln.split('\t')[8]) if ln.count('\t') >= 8 else None
                    if m and m.group(1).split(',')[0] in bad: nd += 1; continue
                fo.write(ln)
        a['gff_lines_dropped_undefined_strand'] = nd
        p = subprocess.run(['gffread', gt, '-g', g, '-w', txfa], capture_output=True, text=True)
        a['gffread_rc'] = p.returncode; a['gffread_err'] = p.stderr[-300:]
        a['transcript_source'] = 'gffread spliced exons from genomic.fna + gff (with UTRs)'
        os.remove(g); os.remove(gt)
        recs = []
        name = None; buf = []
        for ln in open(txfa):
            if ln.startswith('>'):
                if name: recs.append((name, ''.join(buf)))
                name = ln[1:].split()[0]; buf = []
            else: buf.append(ln.strip())
        if name: recs.append((name, ''.join(buf)))
        os.remove(txfa)
        t2g = {}
        for n, s in recs:
            par = tx.get(n)
            gid = gname.get(par) if par else None
            if gid is None or gid not in uni or n in t2g: continue
            t2g[n] = (gid, s)
    else:
        cds = idx.get(u.replace('_genomic.gff.gz', '_cds_from_genomic.fna.gz')); t2g = {}
        a['transcript_source'] = 'cds_from_genomic (CDS only, no UTR): genomic.fna absent'
        name = None; buf = []; items = []
        with opener(cds) as f:
            for ln in f:
                if ln.startswith('>'):
                    if name: items.append((name, ''.join(buf)))
                    name = ln[1:].rstrip('\n'); buf = []
                else: buf.append(ln.strip())
        if name: items.append((name, ''.join(buf)))
        for h, s in items:
            m = re.findall(r'\[db_xref=(GeneID:\d+)\]', h); gid0 = m[-1] if m else None
            lt = re.search(r'\[locus_tag=([^\]]*)\]', h); gn = re.search(r'\[gene=([^\]]*)\]', h)
            cid = (lt.group(1) if lt else '') or (gn.group(1) if gn else '') or gid0 or ''
            gid = cid if cid in uni else (gid0 if gid0 in uni else None)
            n = h.split()[0]
            if gid and n not in t2g: t2g[n] = (gid, s.upper())
    with open(d + '/tx.fa', 'w') as fo, open(d + '/tx2gene.tsv', 'w') as ft:
        for n, (gid, s) in t2g.items():
            if len(s) < 40: continue
            fo.write('>%s\n%s\n' % (n, s)); ft.write('%s\t%s\n' % (n, gid))
    ngenes = len({v[0] for v in t2g.values()})
    a.update({'transcripts_indexed': len(t2g), 'universe_genes_with_transcript': ngenes, 'fraction_universe_with_transcript': ngenes / len(uni)})
    p = subprocess.run(['salmon', 'index', '-t', d + '/tx.fa', '-i', d + '/index', '-k', '31', '-p', CPUS], capture_output=True, text=True)
    a['salmon_index_rc'] = p.returncode; a['salmon_index_err'] = p.stderr[-300:]
    os.remove(d + '/tx.fa')
    audit[key] = a; print(key, json.dumps({k: a[k] for k in a if k not in ('gff_sha256_path',)}), file=sys.stderr)
os.makedirs(W + '/plan', exist_ok=True)
pa = W + '/plan/index2_audit.json'
old = json.load(open(pa)) if os.path.exists(pa) else {}
old.update(audit)
json.dump(old, open(pa, 'w'), indent=1)
