#!/usr/bin/env python3
"""Per repair-candidate study: which sample fields are empty in the literal catalog, and SAMN batches for
BioSample esearch (Accession field). Metadata only; no outcome data."""
import csv, json, sys, os
csv.field_size_limit(10**9)
plan = json.load(open('/work/cohort_plan.json'))
cands = {c['study']: c for c in plan['repair_candidates']}
rows = {}
with open('/inputs/01_catalog/archive_catalog.tsv', newline='') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['record_type'] == 'sra_run' and r['study_accession'] in cands:
            rows.setdefault(r['study_accession'], []).append(r)
os.makedirs('/work/qc', exist_ok=True)
out = []
batches = []
cur = []
for s, rs in sorted(rows.items()):
    sam = sorted({r['biosample'] for r in rs if r['biosample']})
    miss = {k: sum(1 for r in rs if not r[k].strip()) for k in ('tissue', 'genotype', 'treatment', 'replicate', 'duration', 'dose')}
    attrs = sorted({r['all_sample_attributes'][:200] for r in rs})[:3]
    out.append(dict(study=s, runs=len(rs), biosamples=len(sam), species=cands[s]['species'], missing=miss, example_attrs=attrs))
    for x in sam:
        cur.append(x)
        if len(cur) == 40:
            batches.append(cur); cur = []
if cur: batches.append(cur)
reqs = [dict(kind='ncbi_search', db='biosample', query=' OR '.join(f'{x}[Accession]' for x in b), retmax=100,
             reason='missing_metadata',
             selection_rationale='BioSample attribute repair for all repair-candidate studies, batch %d' % i) for i, b in enumerate(batches)]
json.dump(out, open('/work/qc/repair_inventory.json', 'w'), indent=1)
json.dump(reqs, open('/work/qc/repair_requests.json', 'w'))
print(len(out), 'studies', len(batches), 'batches', file=sys.stderr)
