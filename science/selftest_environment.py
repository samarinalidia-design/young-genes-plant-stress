"""Offline self-test of the scientific image; run by ``ygstress doctor --check-images``.

Three things are established on this computer before any paid call:
1. the Python stack imports and the reference estimator runs inside the container;
2. the DESeq2 adapter really executes and returns a complete, valid effect table on
   synthetic counts with a known induced set (fixture, data_kind=test, never evidence);
3. which command-line programs the image holds, so that roles do not have to guess.
"""
import argparse
import csv
import importlib
import importlib.metadata
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

TOOLS = {
    "Rscript": ["--version"], "snakemake": ["--version"], "fastp": ["--version"], "fastqc": ["--version"],
    "multiqc": ["--version"], "salmon": ["--version"], "STAR": ["--version"], "featureCounts": ["-v"],
    "samtools": ["--version"], "bedtools": ["--version"], "minimap2": ["--version"], "gffread": ["--version"],
    "orthofinder": ["-h"], "diamond": ["version"], "mmseqs": ["version"], "hmmsearch": ["-h"],
    "mafft": ["--version"], "iqtree": ["--version"], "iqtree2": ["--version"], "iqtree3": ["--version"],
    "miniprot": ["--version"], "genmap": ["--version"], "seqkit": ["version"], "pigz": ["--version"],
    "blastp": ["-version"], "tblastn": ["-version"], "hisat2": ["--version"], "MCScanX": ["-h"],
    "pandoc": ["--version"], "soffice": ["--version"], "pdftoppm": ["-v"], "git": ["--version"],
    "fasterq-dump": ["--version"], "vdb-validate": ["--version"],
}
MODULES = {"numpy": "numpy", "pandas": "pandas", "scipy": "scipy", "matplotlib": "matplotlib",
           "yaml": "PyYAML", "jsonschema": "jsonschema", "docx": "python-docx", "pypdf": "pypdf", "PIL": "Pillow"}


def tool_inventory():
    found = {}
    for name, arguments in TOOLS.items():
        path = shutil.which(name)
        entry = {"available": bool(path)}
        if path:
            try:
                p = subprocess.run([name] + arguments, capture_output=True, text=True, timeout=60, check=False)
                lines = [x.strip() for x in (p.stdout + "\n" + p.stderr).splitlines() if x.strip()]
                entry["version"] = lines[0][:160] if lines else ""
            except (OSError, subprocess.TimeoutExpired):
                entry["version"] = "present; version query failed"
        found[name] = entry
    return found


def python_stack():
    result = {}
    for name, distribution in MODULES.items():
        try:
            importlib.import_module(name)
            try:
                result[name] = importlib.metadata.version(distribution)
            except importlib.metadata.PackageNotFoundError:
                result[name] = "imported"
        except Exception as exc:  # noqa: BLE001
            result[name] = "FAILED: " + str(exc)[:200]
    return result


def estimator_check():
    """The reference estimator on a tiny table with a known answer (0.5)."""
    try:
        import pandas as pd
        from ygstress.analysis import run_reference
    except Exception as exc:  # noqa: BLE001
        return {"status": "failed", "error": "cannot import the reference estimator from /reference: " + str(exc)[:300]}
    features, effects = [], []
    for k in range(4):
        species = "sp%d" % k
        for age in ("young", "ancient"):
            for n in range(8):
                gene = age[0] + str(n)
                features.append(dict(species=species, gene_id=gene, age_class=age, orthogroup=species + gene,
                                     cds_length=1000, gc=.5, mappability=.98, include_primary=1))
                induced = n < (6 if age == "young" else 2)
                effects.append(dict(species=species, gene_id=gene, contrast_id="c1", study_id="s%d" % k,
                                    experiment_cluster="e%d" % k, taxonomic_family="fam%d" % (k // 2), stress="cold",
                                    control_mean=40, log2fc=2 if induced else 0, lfc_se=.2,
                                    padj=.01 if induced else .9, eligible=1))
    contract = {"data_kind": "test", "induction_log2fc": 1.0, "fdr": 0.05, "continuous_effect_clip": 10.0,
                "minimum_matched_young": 2, "minimum_young_coverage": 0.8, "maximum_smd": 0.1,
                "minimum_taxonomic_families": 2, "bootstrap_replicates": 200, "alpha": 0.05, "seed": 1,
                "minimum_relevant_risk_difference": 0.05,
                "matching_cuts": {"control": [0, 0.5, 1.5, 2.5, 4, 12], "length": [0, 2.3, 2.7, 3.1, 3.6, 8],
                                  "gc": [0, 0.35, 0.5, 0.65, 1], "mappability": [0, 0.8, 0.95, 1]}}
    with tempfile.TemporaryDirectory(dir="/tmp") as tmp:
        result = run_reference(pd.DataFrame(features), pd.DataFrame(effects), contract, Path(tmp))
    ok = abs(result["estimate"] - 0.5) < 1e-12 and result["n_taxonomic_families"] == 2
    return {"status": "passed" if ok else "failed", "estimate": result["estimate"]}


def write_tsv(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def adapter_check(adapter, folder):
    """Synthetic negative-binomial counts: 150 genes induced fourfold, 150 never expressed."""
    import numpy as np
    import pandas as pd
    if not shutil.which("Rscript"):
        return {"status": "failed", "error": "Rscript is not installed in the scientific image"}
    rng = np.random.default_rng(20261128)
    n_genes, n_induced, n_silent = 2000, 150, 150
    genes = ["TG%05d" % i for i in range(n_genes)]
    base = rng.lognormal(mean=5.0, sigma=1.4, size=n_genes)
    base[-n_silent:] = 0.0
    samples = ["c1", "c2", "c3", "c4", "s1", "s2", "s3", "s4"]
    depth = rng.uniform(0.7, 1.4, size=len(samples))
    counts = np.zeros((n_genes, len(samples)), dtype=int)
    for j, sample in enumerate(samples):
        mean = base * depth[j]
        if sample.startswith("s"):
            mean = mean.copy()
            mean[:n_induced] *= 4.0
        dispersion = 0.04 + 1.5 / np.maximum(mean, 1.0)
        shape = 1.0 / dispersion
        counts[:, j] = np.where(mean > 0, rng.negative_binomial(shape, shape / (shape + np.maximum(mean, 1e-9))), 0)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(counts, index=genes, columns=samples)
    frame.index.name = "gene_id"
    frame.to_csv(folder / "counts.tsv", sep="\t")
    write_tsv(folder / "samples.tsv", [
        dict(sample_id=s, biological_unit="plant_" + s, condition="stress" if s.startswith("s") else "control",
             batch="b1", species="Testus fixturae", tissue="leaf", genotype="wt", time_hours=24) for s in samples])
    # A second species in the same feature table: the adapter has to select its own species.
    features = [dict(species="Testus fixturae", gene_id=g, age_class="ancient", orthogroup="OG" + g,
                     cds_length=1200, gc=0.45, mappability=1.0, include_primary=1) for g in genes]
    features += [dict(species="Alter fixturae", gene_id="AG%05d" % i, age_class="ancient", orthogroup="OGA%d" % i,
                      cds_length=900, gc=0.5, mappability=1.0, include_primary=1) for i in range(50)]
    write_tsv(folder / "features.tsv", features)
    (folder / "contrast.json").write_text(json.dumps({
        "control": "control", "treatment": "stress", "contrast_id": "selftest_c1", "study_id": "selftest",
        "experiment_cluster": "selftest_e1", "taxonomic_family": "Testaceae", "stress": "cold"}))
    command = ["Rscript", str(adapter), str(folder / "counts.tsv"), str(folder / "samples.tsv"),
               str(folder / "features.tsv"), str(folder / "contrast.json"), str(folder / "effects.tsv")]
    try:
        p = subprocess.run(command, capture_output=True, text=True, timeout=1800, check=False)
    except subprocess.TimeoutExpired:
        return {"status": "failed", "error": "the adapter did not finish within 30 minutes"}
    if p.returncode != 0 or not (folder / "effects.tsv").is_file():
        return {"status": "failed", "error": "the adapter exited with code %d" % p.returncode,
                "stderr_tail": p.stderr[-1500:]}
    effects = pd.read_csv(folder / "effects.tsv", sep="\t", dtype=str, keep_default_na=False)
    try:
        from ygstress.analysis import EFFECTS, validate_effect_block
        if not EFFECTS.issubset(effects.columns):
            raise ValueError("missing columns: " + ", ".join(sorted(EFFECTS - set(effects.columns))))
        genome = pd.DataFrame(features)
        validate_effect_block(genome.loc[genome.species == "Testus fixturae"], effects)
    except Exception as exc:  # noqa: BLE001
        return {"status": "failed", "error": "adapter output is not a valid effect block: " + str(exc)[:400]}
    eligible = effects.loc[effects.eligible == "1"].copy()
    eligible["log2fc"] = eligible.log2fc.astype(float)
    eligible["padj"] = eligible.padj.astype(float)
    called = set(eligible.loc[(eligible.log2fc >= 1) & (eligible.padj <= 0.05), "gene_id"])
    induced, null = set(genes[:n_induced]), set(genes[n_induced:-n_silent])
    recall = len(called & induced) / n_induced
    false_rate = len(called & null) / len(null)
    silent_eligible = int(effects.loc[effects.gene_id.isin(genes[-n_silent:]), "eligible"].astype(int).sum())
    ok = recall >= 0.6 and false_rate <= 0.05 and silent_eligible == 0
    return {"status": "passed" if ok else "failed", "induced_recovered": round(recall, 3),
            "null_called": round(false_rate, 4), "never_expressed_marked_eligible": silent_eligible,
            "rows": int(len(effects)), "data_kind": "test"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    parser.add_argument("--adapter", default="/reference/science/effects_from_counts.R")
    parser.add_argument("--skip-adapter", action="store_true")
    args = parser.parse_args()
    report = {"python": python_stack(), "tools": tool_inventory()}
    report["estimator"] = estimator_check()
    if args.skip_adapter:
        report["r_adapter"] = {"status": "skipped"}
    else:
        with tempfile.TemporaryDirectory(dir=str(Path(args.out).resolve().parent)) as tmp:
            try:
                report["r_adapter"] = adapter_check(args.adapter, tmp)
            except Exception as exc:  # noqa: BLE001
                report["r_adapter"] = {"status": "failed", "error": str(exc)[:500]}
    python_ok = not any(str(v).startswith("FAILED") for v in report["python"].values())
    report["status"] = "passed" if (python_ok and report["estimator"]["status"] == "passed"
                                    and report["r_adapter"]["status"] == "passed") else "failed"
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n")
    print(report["status"])


if __name__ == "__main__":
    main()
