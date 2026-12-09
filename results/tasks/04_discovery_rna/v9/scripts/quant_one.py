"""Stream consumer for ONE SRA run: vdb-validate -> fasterq-dump --stdout --split-spot --skip-technical -> fastp --stdin
(gzip -z 1 under $TMPDIR, no named pipes) -> salmon quant -> gene-level counts. Trimmed reads are deleted before exit.
Layout is detected from the first two spots (interleaved mates share a spot name).
Args: --manifest M --index DIR --out DIR --tx2gene-dir DIR"""
import argparse, json, os, subprocess, sys, shutil, glob, re, collections, gzip
ap = argparse.ArgumentParser()
ap.add_argument('--manifest', required=True); ap.add_argument('--index-dir', required=True)
ap.add_argument('--out', required=True); ap.add_argument('--unit', required=True)
a = ap.parse_args()
cpus = os.environ.get('YG_CPUS', '4'); tmp = os.environ.get('TMPDIR', '/work/.scratch')
man = json.load(open(a.manifest)); obj = man['files'][0]
os.makedirs(a.out, exist_ok=True)
work = os.path.join(tmp, 'q_' + a.unit); shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
def run(cmd, **k):
    print('+', ' '.join(cmd), file=sys.stderr); return subprocess.run(cmd, check=True, **k)
# species from unit -> runs.tsv
sp = None; lay = None
for l in open('/work/plan/runs.tsv'):
    c = l.rstrip('\n').split('\t')
    if c[0] == a.unit: sp = c[2]; lay = c[5]
if sp is None: sys.exit('unit not in plan/runs.tsv')
# offline VDB configuration: no remote resolver / cloud identity calls (container has no network)
cfgdir = os.path.join(work, 'ncbi'); os.makedirs(cfgdir, exist_ok=True)
cfg = os.path.join(cfgdir, 'user-settings.mkfg')
open(cfg, 'w').write('/repository/remote/disabled = "true"\n/repository/remote/main/SDL.2/disabled = "true"\n'
                     '/libs/cloud/report_instance_identity = "false"\n/libs/cloud/accept_aws_charges = "false"\n'
                     '/LIBS/GUID = "00000000-0000-0000-0000-000000000000"\n/repository/user/cache-disabled = "true"\n')
os.environ['NCBI_SETTINGS'] = cfg; os.environ['NCBI_VDB_QUALITY'] = 'R'
os.environ['HOME'] = cfgdir; os.makedirs(os.path.join(cfgdir, '.ncbi'), exist_ok=True)
shutil.copy(cfg, os.path.join(cfgdir, '.ncbi', 'user-settings.mkfg'))
idx = os.path.join(a.index_dir, sp, 'index'); t2g = os.path.join(a.index_dir, sp, 'tx2gene.tsv')
# SRA object must be named like an accession for vdb tools: link into scratch
sra = os.path.join(work, a.unit); os.symlink(obj, sra)
v = subprocess.run(['vdb-validate', sra], capture_output=True, text=True)
open(os.path.join(a.out, 'vdb_validate.txt'), 'w').write(v.stdout + v.stderr)
if v.returncode != 0 or re.search(r'\b(corrupt|invalid|inconsistent)\b', v.stdout + v.stderr, re.I): sys.exit('vdb-validate failed')
# layout probe
paired = (lay.upper() == 'PAIRED')   # fallback: layout declared in ENA run metadata (plan/runs.tsv)
probe = 'metadata'
try:   # probe: first 8 lines (2 spots) of the split-spot stream; interleaved mates share the spot name
    pp = subprocess.Popen(['fasterq-dump', sra, '--stdout', '--split-spot', '--skip-technical', '-t', work, '-e', '1'],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    lines = [pp.stdout.readline().rstrip('\n') for _ in range(8)]
    pp.kill(); pp.wait()
    heads = [lines[0], lines[4]]
    key = lambda h: h[1:].split()[0].split('/')[0]
    if all(h.startswith('@') for h in heads):
        paired = key(heads[0]) == key(heads[1]); probe = 'reads'
    print('layout probe', heads, file=sys.stderr)
except Exception as e:
    print('probe failed, using ENA layout:', e, file=sys.stderr)
print('layout', 'paired' if paired else 'single', 'source', probe, 'ENA says', lay, file=sys.stderr)
fp = os.path.join(a.out, 'fastp.json'); r1 = os.path.join(work, 'trim_1.fq.gz'); r2 = os.path.join(work, 'trim_2.fq.gz')
derr = open(os.path.join(work, 'dump.err'), 'w')
dump = subprocess.Popen(['fasterq-dump', sra, '--stdout', '--split-spot', '--skip-technical', '-t', work, '-e', cpus], stdout=subprocess.PIPE, stderr=derr)
fcmd = ['fastp', '--stdin', '-w', cpus, '-z', '1', '-j', fp, '-h', os.path.join(work, 'fastp.html'), '-o', r1]
if paired: fcmd += ['--interleaved_in', '-O', r2]
fr = subprocess.run(fcmd, stdin=dump.stdout); dump.stdout.close(); rc = dump.wait()
derr.close()
if rc != 0 or fr.returncode != 0: print(open(os.path.join(work, 'dump.err')).read()[-1500:], file=sys.stderr)
if rc != 0 or fr.returncode != 0: sys.exit('fasterq-dump rc=%s fastp rc=%s' % (rc, fr.returncode))
q = os.path.join(a.out, 'salmon')
sc = ['salmon', 'quant', '-i', idx, '-l', 'A', '-p', cpus, '--validateMappings', '-o', q]
sc += ['-1', r1, '-2', r2] if paired else ['-r', r1]
run(sc)
for f in glob.glob(os.path.join(work, '*.gz')): os.remove(f)
shutil.copy(os.path.join(q, 'quant.sf'), os.path.join(a.out, 'quant.sf'))
shutil.copy(os.path.join(q, 'aux_info', 'meta_info.json'), os.path.join(a.out, 'salmon_meta_info.json'))
shutil.copy(os.path.join(q, 'lib_format_counts.json'), os.path.join(a.out, 'lib_format_counts.json'))
g = {}
for l in open(t2g):
    x = l.rstrip('\n').split('\t'); g[x[0]] = x[1]
cnt = collections.defaultdict(float); tpm = collections.defaultdict(float)
with open(os.path.join(a.out, 'quant.sf')) as fh:
    next(fh)
    for l in fh:
        x = l.rstrip('\n').split('\t'); gg = g[x[0]]; cnt[gg] += float(x[4]); tpm[gg] += float(x[3])
with open(os.path.join(a.out, 'gene_counts.tsv'), 'w') as o:
    o.write('gene_id\tnumreads\ttpm\n')
    for k in sorted(cnt): o.write('%s\t%.4f\t%.4f\n' % (k, cnt[k], tpm[k]))
json.dump({'unit': a.unit, 'species': sp, 'paired': paired, 'layout_source': probe, 'ena_layout': lay}, open(os.path.join(a.out, 'layout.json'), 'w'))
shutil.rmtree(work, ignore_errors=True)
