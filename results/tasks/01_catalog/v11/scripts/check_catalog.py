import csv, json, re, sys, collections
csv.field_size_limit(10**9)
pat = {'study_accession': r'^[SDE]RP\d+$', 'bioproject': r'^PRJ(NA|EB|DB)\d+$', 'geo_series': r'^GSE\d+$',
       'experiment': r'^[SDE]RX\d+$', 'sample': r'^[SDE]RS\d+$', 'biosample': r'^SAM[NED]A?\d+$',
       'run': r'^[SDE]RR\d+$', 'assembly_accession': r'^GC[AF]_\d+\.\d+$'}
bad = collections.Counter(); tot = collections.Counter(); ex = {}
types = collections.Counter(); runs = set(); dup = 0
with open('/work/archive_catalog.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        types[r['record_type']] += 1
        if r['record_type'] == 'sra_run':
            if r['run'] in runs: dup += 1
            runs.add(r['run'])
        for k, p in pat.items():
            v = r.get(k, '')
            if not v: continue
            for x in re.split(r'[;,|]', v):
                x = x.strip()
                if not x: continue
                tot[k] += 1
                if not re.match(p, x):
                    bad[k] += 1; ex.setdefault(k, []).append(x) if len(ex.get(k, [])) < 3 else None
out = {'record_types': types, 'checked': tot, 'malformed': bad, 'malformed_examples': ex, 'duplicate_run_rows': dup}
import os
os.makedirs('/work/qc', exist_ok=True)
json.dump(out, open('/work/qc/accession_check.json', 'w'), indent=1)
print(json.dumps(out), file=sys.stderr)
