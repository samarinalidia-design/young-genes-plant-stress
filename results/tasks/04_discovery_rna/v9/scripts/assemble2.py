"""04_discovery_rna v2 adapter: reuse per-run gene counts (derived cache of the accepted v7 consumer, unchanged) ->
crosswalk to the CURRENT features.tsv universe (03_age revised) -> DESeq2 (effects_from_counts.R, unchanged) per contrast ->
discovery_effects.tsv, raw_sources.tsv, processing_audit.json. No zero-imputation: universe genes without a transcript are
counted 0 and are ineligible (>=10 counts in >=3 samples rule), never treated as measured.
"""
import csv, json, os, re, subprocess, sys, collections
W = '/work'; OUT = W + '/de'; os.makedirs(OUT, exist_ok=True)
KEYMAP = {'Malus_domestica': 'malus_domestica_golden', 'Solanum_lycopersicum': 'solanum_lycopersicum_gca000188115v5cm'}
feat = collections.defaultdict(list)
with open('/inputs/03_age/features.tsv') as fh:
    next(fh)
    for l in fh:
        c = l.split('\t', 2); feat[c[0]].append(c[1])
man = {r['run_accession']: r for r in csv.DictReader(open('/inputs/02_cohorts/cohort_manifest.tsv'), delimiter='\t') if r['cohort'] == 'discovery'}
runs = list(csv.DictReader(open(W + '/plan/runs.tsv'), delimiter='\t'))
ia = json.load(open(W + '/plan/index_audit_all.json'))
DM = json.load(open('/work/dataset_manifest.json'))
ents = DM if isinstance(DM, list) else DM.get('objects', DM.get('entries', []))
derived = {}
for e in ents:
    if e.get('kind') == 'stream_quant' and e.get('unit'):
        # several derived entries per unit (index v1 and index2): the latest derivation is the index2 one
        if e['unit'] not in derived or e.get('derived_utc', '') > derived[e['unit']][1]: derived[e['unit']] = (e['dataset_path'], e.get('derived_utc', ''))
derived = {k: v[0] for k, v in derived.items()}
I2 = json.load(open(W + '/plan/index2_audit.json'))
def qpath(run, name):
    p = derived.get(run)
    for c in ([p + '/files/quant/%s/%s' % (run, name), p + '/quant/%s/%s' % (run, name)] if p else []) + ['%s/quant/%s/%s' % (W, run, name)]:
        if os.path.exists(c): return c
    return None

# discovery runs by species with feature-species name
rows = list(man.values())
unproc = []; groups = collections.OrderedDict()
for r in rows:
    sp = r['species'].replace(' ', '_')
    if sp not in feat: unproc.append([r['run_accession'], sp, r['study_id']]); continue
    groups.setdefault((sp, r['experiment_cluster']), []).append(r)

def norm_variants(g):
    return {'identity': g, 'strip_gene_prefix': re.sub(r'^gene[:_-]', '', g), 'strip_version': re.sub(r'\.\d+$', '', g),
            'lower': g.lower()}
t2g_cache = {}
def tx2gene_genes(sp):
    if sp in t2g_cache: return t2g_cache[sp]
    key = KEYMAP.get(sp, sp.lower())
    s = set()
    p2 = '%s/index2/%s/tx2gene.tsv' % (W, key)
    pp = '/previous/index2/%s/tx2gene.tsv' % key
    # index2 tx2gene of the accepted consumer: /work if present, else /previous (not persisted for 4 species in call 1); never the v1 plan files
    if not os.path.exists(p2) and os.path.exists(pp): p2 = pp
    if not os.path.exists(p2) and key not in I2:
        p2 = '%s/plan/tx2gene/%s.tsv' % (W, key)   # species indexed with v1 (Ensembl cDNA), e.g. Arabidopsis
    if os.path.exists(p2):
        for l in open(p2):
            s.add(l.rstrip('\n').split('\t')[1])
    # always add gene ids present in the species' own gene_counts files (index2 tx2gene of 4 species was not persisted)
    for (sp2, _), rs in groups.items():
        if sp2 != sp: continue
        for x in rs:
            q = qpath(x['run_accession'], 'gene_counts.tsv')
            if q:
                for l in list(open(q))[1:]: s.add(l.split('\t', 1)[0])
    if not s: raise SystemExit('no transcriptome gene ids for ' + key)
    t2g_cache[sp] = s; return s
crosswalk = {}
for sp in sorted({s for s, _ in groups}):
    q = tx2gene_genes(sp); U = set(feat[sp]); best = None
    for name in ('identity', 'strip_gene_prefix', 'strip_version', 'lower'):
        if name == 'lower':
            mapped = {g: u for g in q for u in [g] if g.lower() in {x.lower() for x in U}} if False else None
        Ul = {x.lower(): x for x in U} if name == 'lower' else None
        n = 0; mp = {}
        for g in q:
            v = norm_variants(g)[name]
            if name == 'lower':
                u = Ul.get(v)
            else:
                u = v if v in U else None
            if u is not None: mp[g] = u; n += 1
        if best is None or n > best[1]: best = (name, n, mp)
    name, n, mp = best
    crosswalk[sp] = {'method': name, 'transcriptome_genes': len(q), 'mapped_to_universe': n, 'fraction_mapped': n / max(1, len(q)),
                     'universe_genes': len(U), 'universe_genes_with_transcript': len(set(mp.values())),
                     'many_to_one': n - len(set(mp.values()))}
    k2 = KEYMAP.get(sp, sp.lower())
    if k2 in I2:
        crosswalk[sp].update({'cdna_file': 'RefSeq-based index2: ' + I2[k2]['transcript_source'] + ' ; ' + I2[k2]['gff_url'], 'cdna_sha256': I2[k2]['gff_sha256_path'],
                              'transcripts_indexed': I2[k2]['transcripts_indexed'], 'fraction_universe_with_transcript': I2[k2]['fraction_universe_with_transcript']})
    else:
        crosswalk[sp].update({'cdna_file': ia[k2]['cdna_file'], 'cdna_sha256': ia[k2]['sha256']})
    crosswalk[sp]['_map'] = mp
audit = {'contrasts': {}, 'unprocessable_runs': unproc, 'crosswalk': {k: {a: b for a, b in v.items() if a != '_map'} for k, v in crosswalk.items()}, 'problems': []}
HEADER = 'species gene_id contrast_id study_id experiment_cluster taxonomic_family stress control_mean log2fc lfc_se padj eligible'.split()
tables = []; srcrows = []
for (sp, cl), rs in groups.items():
    cx = crosswalk[sp]
    ctrl = [x for x in rs if x['condition'] == 'control' or x['stress'] == 'control'] if False else None
    ctrl = [x for x in rs if x['role'] == 'control'] if 'role' in rs[0] else None
    # control/treated from plan runs.tsv (condition column) which carries the stress label; control = 'control'
    cond = {r['run']: r['condition'] for r in runs}
    ctrl = [x for x in rs if cond.get(x['run_accession']) == 'control']; treat = [x for x in rs if cond.get(x['run_accession']) not in (None, 'control')]
    stress = cond[treat[0]['run_accession']] if treat else 'NA'
    cid = '%s_%s' % (cl, stress); study = rs[0]['study_id']; fam = rs[0]['taxonomic_family']
    info = {'species': sp, 'study': study, 'n_control': len(ctrl), 'n_treated': len(treat), 'n_runs_in_manifest': len(rs)}
    audit['contrasts'][cid] = info
    ids_all = [x['run_accession'] for x in ctrl + treat]
    miss = [i for i in ids_all if qpath(i, 'gene_counts.tsv') is None]
    info['missing_units'] = miss
    srcrows.append([study, sp, cl, 'rna_fastq', 'SRA mirror sra-pub-run-odp via stream_quant (derived cache, consumer scripts/quant_one.py unchanged); fastp+salmon on transcriptome ' + cx['cdna_file'],
                    'no published raw-count matrix probed/used; complete universe from own quantification; transcriptome genes crosswalked to features.tsv (method %s, %.4f mapped)' % (cx['method'], cx['fraction_mapped']),
                    ';'.join(ids_all), 'processed' if not miss else 'incomplete: ' + ','.join(miss)])
    if miss: audit['problems'].append('%s missing units %s' % (cid, miss)); continue
    if cx['fraction_mapped'] < 0.9: audit['problems'].append('%s gene identifiers do not map onto features universe (%.3f)' % (cid, cx['fraction_mapped'])); continue
    if len(ctrl) < 3 or len(treat) < 3: audit['problems'].append('%s fewer than 3 units per arm' % cid); continue
    meta = {}; cts = {}
    for i in ids_all:
        m = man[i]
        for k in ('tissue', 'genotype', 'time_hours'): meta.setdefault(k, set()).add(m[k])
        d = collections.defaultdict(float)
        for l in list(open(qpath(i, 'gene_counts.tsv')))[1:]:
            g, n, _ = l.rstrip('\n').split('\t')
            u = cx['_map'].get(g)
            if u is not None: d[u] += float(n)
        cts[i] = d
        mi = json.load(open(qpath(i, 'salmon_meta_info.json'))); fj = json.load(open(qpath(i, 'fastp.json')))
        info.setdefault('runs', {})[i] = {'mapping_rate_pct': mi.get('percent_mapped'), 'num_processed': mi.get('num_processed'),
            'paired': json.load(open(qpath(i, 'layout.json')))['paired'],
            'reads_after_filter': fj.get('summary', {}).get('after_filtering', {}).get('total_reads')}
    if any(len(v) != 1 for v in meta.values()): audit['problems'].append('%s stratum not unique %s' % (cid, {k: sorted(v) for k, v in meta.items()})); continue
    bu = [man[i]['biological_unit'] for i in ids_all]
    if len(set(bu)) != len(bu): audit['problems'].append('%s duplicated biological units' % cid); continue
    genes = feat[sp]
    info['universe_genes'] = len(genes); info['universe_genes_without_transcript'] = sum(1 for g in genes if g not in cts[ids_all[0]])
    with open('%s/%s_counts.tsv' % (OUT, cid), 'w') as o:
        o.write('gene_id\t' + '\t'.join(ids_all) + '\n')
        for g in genes: o.write(g + '\t' + '\t'.join(str(int(round(cts[i].get(g, 0.0)))) for i in ids_all) + '\n')
    with open('%s/%s_samples.tsv' % (OUT, cid), 'w') as o:
        o.write('sample_id\tbiological_unit\tcondition\tbatch\tspecies\ttissue\tgenotype\ttime_hours\n')
        cset = {c['run_accession'] for c in ctrl}
        for i in ids_all:
            m = man[i]; o.write('\t'.join([i, m['biological_unit'], 'control' if i in cset else 'treated', 'b1', sp, m['tissue'], m['genotype'], m['time_hours']]) + '\n')
    json.dump({'control': 'control', 'treatment': 'treated', 'contrast_id': cid, 'study_id': study, 'experiment_cluster': cl,
               'taxonomic_family': fam, 'stress': stress}, open('%s/%s_contrast.json' % (OUT, cid), 'w'))
    eff = '%s/%s_effects.tsv' % (OUT, cid)
    p = subprocess.run(['Rscript', W + '/scripts/effects_from_counts.R', '%s/%s_counts.tsv' % (OUT, cid), '%s/%s_samples.tsv' % (OUT, cid),
                        '/inputs/03_age/features.tsv', '%s/%s_contrast.json' % (OUT, cid), eff], capture_output=True, text=True)
    if p.returncode != 0: audit['problems'].append('%s DESeq2 failed: %s' % (cid, p.stderr[-400:])); continue
    tables.append((sp, cid, eff))
    rr = list(csv.DictReader(open(eff), delimiter='\t'))
    info['rows'] = len(rr); info['eligible'] = sum(int(r['eligible']) for r in rr); info['eligible_fraction'] = info['eligible'] / len(rr)
n = 0
with open(W + '/discovery_effects.tsv', 'w') as o:
    o.write('\t'.join(HEADER) + '\n')
    for sp, cid, eff in sorted(tables):
        for r in csv.DictReader(open(eff), delimiter='\t'):
            o.write('\t'.join(r[h] for h in HEADER) + '\n'); n += 1
audit['total_rows'] = n; audit['n_contrasts_written'] = len(tables)
audit['expected_rows'] = sum(len(feat[sp]) for sp, _, _ in tables)
audit['method'] = {'quant': 'fastp + salmon --validateMappings -l A, k=31 index without decoys; Arabidopsis: Ensembl Plants TAIR10 cDNA, other species RefSeq-based index2 (spliced exons with UTRs; sorghum and apple CDS-only, so UTR reads unmapped and mapping rate lower, 65-80%); accepted v7 consumer reused byte-for-byte from derived cache',
    'de': 'DESeq2 via reference effects_from_counts.R unchanged; raw MLE log2FC; BH among eligible genes; eligible = >=10 counts in >=3 samples',
    'multimapping': 'salmon EM; gene = sum of transcript NumReads; mapping rates per run in contrasts; no decoys, so reads from unannotated loci may inflate counts (limitation)',
    'annotation_compat': 'see crosswalk: transcriptome gene IDs mapped onto the current features.tsv universe per species',
    'unprocessable': 'runs of species without a universe in features.tsv (Coffea canephora, Picea abies, Phoenix dactylifera ...) are listed, never zero-imputed'}
json.dump(audit, open(W + '/processing_audit.json', 'w'), indent=1)
with open(W + '/raw_sources.tsv', 'w') as o:
    o.write('study_id\tspecies\texperiment_cluster\tasset_type\tsource\treason\truns\tstatus\n')
    for r in srcrows: o.write('\t'.join(r) + '\n')
    for run, spn, st in unproc:
        o.write('\t'.join([st, spn, 'NA', 'none', 'none', 'species has no gene universe in features.tsv; unprocessable', run, 'unprocessable']) + '\n')
print(json.dumps({k: audit[k] for k in ('total_rows', 'expected_rows', 'n_contrasts_written', 'problems')}), file=sys.stderr)
